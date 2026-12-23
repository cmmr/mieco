# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# alpha_lm()'s model means and slopes, and their pairwise differences, at
# chosen values of the other variables: emmeans' emmeans(), emtrends() and
# pairs() of the one fitted model.
#
# The reference grid is emmeans': every combination of the term of
# interest's levels and the values in `at`; other numeric variables at
# their mean over the samples tested, other categorical variables averaged
# over their levels with equal weights. Two differences, both decided with
# the user (D5, 2026-12-02): a numeric variable the comparison depends on
# (one the term of interest interacts with, or `trend` when it enters
# through a spline or another function) defaults to its median, not its
# mean; and a categorical variable the term of interest interacts with
# must be fixed in `at` (emmeans averages over it, with a note).
#------------------------------------------------------------------------------


# alpha_lm()'s `at`, `trend`, `mu` and `alternative`, checked.
lm_emm_args <- function (at, trend, mu, alternative) {

  if (!is.null(at)) {
    if (is.list(at) && !is.data.frame(at)) {
      nms <- names(at)
      if (!length(at) || is.null(nms) || any(is.na(nms) | !nzchar(nms)) || anyDuplicated(nms))
        stop_input(
          '`at` must be a numeric vector of positions, such as `at = c(7, 28)`, ',
          'or a list naming variables, such as `at = list(day = c(7, 28))`.', arg = 'at' )
      for (v in nms) {
        a <- at[[v]]
        if (!is.atomic(a) || !is.null(dim(a)) || !length(a) || anyNA(a))
          stop_input('`at$', v, '` must be a vector of values, without NA.', arg = 'at')
      }
    }
    else if (!is.numeric(at) || !is.null(dim(at)) || !length(at) || !all(is.finite(at)))
      stop_input(
        '`at` must be a numeric vector of positions, such as `at = c(7, 28)`, ',
        'or a list naming variables, such as `at = list(day = c(7, 28))`.', arg = 'at' )
  }

  if (!is.null(trend) && (!is.character(trend) || length(trend) != 1L || is.na(trend) || !nzchar(trend)))
    stop_input('`trend` must be the name of a numeric variable of `formula`, such as `trend = "day"`.', arg = 'trend')

  if (!is.numeric(mu) || length(mu) != 1L || !is.finite(mu))
    stop_input('`mu` must be a single finite number.', arg = 'mu')

  alts <- c('two.sided', 'less', 'greater')
  if (!is.character(alternative) || length(alternative) != 1L || !alternative %in% alts)
    stop_input("`alternative` must be 'two.sided', 'less', or 'greater'.", arg = 'alternative')

  list(at = at, trend = trend, mu = as.double(mu), alternative = alternative)
}


#------------------------------------------------------------------------------
# The reference grid of a model: one design row per grid point and level of
# the term of interest, averaged over the other categorical variables (for
# `trend`, the derivative of that row along the variable).
#
#   des    da_design()'s (with `terms`, whose predvars keep a spline's
#          knots where the samples placed them).
#   at     NULL, positions (numeric) on the x-axis, or a named list.
#
# Returns list(grid (a data frame of the grid's variables, a row per
# point; no columns for a single point), levels (the term of interest's
# levels, or NULL when it isn't categorical), R ((points x levels) x P
# design rows, by point, then level), trend).
#------------------------------------------------------------------------------
lm_grid <- function (des, at, trend) {

  data  <- des$data
  gname <- des$groups
  tt    <- stats::terms(des$formula)
  fm    <- attr(tt, 'factors')
  ord   <- attr(tt, 'order')
  if (!length(fm)) fm <- matrix(0L, 0L, 0L)  # nocov: a grid needs a term, trend or `at` variable of the formula
  vars  <- all.vars(des$formula)
  isnum <- vapply(data[vars], is.numeric, logical(1))
  nums  <- vars[isnum]
  facs  <- vars[!isnum]
  glev  <- if (!is.null(gname) && !isnum[[gname]]) attr(des$X, 'xlevels')[[gname]]

  # The data columns each variable of the model frame (a row of `fm`, such
  # as "splines::ns(day, 3)") uses, and the variables that share a term
  # with `v`.
  rv <- lapply(rownames(fm), function (r) all.vars(str2lang(r)))
  partners <- function (v) {
    rows <- which(vapply(rv, function (u) v %in% u, logical(1)))
    cols <- which(colSums(fm[rows, , drop = FALSE] > 0) > 0 & ord > 1L)
    if (!length(cols)) return (character(0))
    setdiff(unique(unlist(rv[rowSums(fm[, cols, drop = FALSE] > 0) > 0])), v)
  }

  if (!is.null(trend)) {
    if (!trend %in% vars)
      stop_input('`trend` must be a variable of `formula`: ', name_list(trend), ' is not.', arg = 'trend')
    if (!isnum[[trend]])
      stop_input('`trend` must be a numeric variable: `', trend, '` is categorical.', arg = 'trend')
  }

  # The x-axis that a numeric `at` gives positions on.
  xaxis <- function () {
    if (!is.null(trend)) return (trend)
    if (!is.null(gname) && isnum[[gname]]) return (gname)
    p <- if (!is.null(glev)) intersect(partners(gname), nums)
    if (!length(p)) p <- setdiff(nums, gname)
    if (length(p) == 1L) return (p)
    if (length(p))
      stop_input(
        '`at` gives positions along one numeric variable, but `formula` has ',
        'several (', name_list(p), '): name it, as in `at = list(', p[[1]],
        ' = c(...))`.', arg = 'at' )
    stop_input('`at` gives positions along a numeric variable, but `formula` has none.', arg = 'at')
  }


  #--------------------------------------------------------
  # The grid's variables and values.
  #--------------------------------------------------------
  gvals <- list()
  if (is.list(at)) {
    bad <- setdiff(names(at), vars)
    if (length(bad))
      stop_input('`at` must name variables of `formula`; ', name_list(bad), ' is not one.', arg = 'at')
    if (!is.null(glev) && gname %in% names(at))
      stop_input('`at` can\'t fix `', gname, '`, the term of interest: its levels are the ones compared.', arg = 'at')
    for (v in names(at)) {
      a <- at[[v]]
      if (isnum[[v]]) {
        if (!is.numeric(a) || !all(is.finite(a)))
          stop_input('`at$', v, '` must be numbers, as `', v, '` is numeric.', arg = 'at')
        gvals[[v]] <- as.double(unique(a))
      }
      else {
        lv  <- levels(data[[v]])
        a   <- unique(as.character(a))
        bad <- setdiff(a, lv)
        if (length(bad))
          stop_input('`at$', v, '` must be levels of `', v, '` (', name_list(lv), '); ', name_list(bad), ' is not.', arg = 'at')
        gvals[[v]] <- factor(a, levels = lv)
      }
    }
  }
  else if (!is.null(at)) {
    gvals[[xaxis()]] <- as.double(unique(at))
  }

  # What the comparison depends on, when `at` doesn't say: a slope that
  # changes along `trend` (it enters through a spline or other function)
  # at trend's median; for levels, the one numeric variable the term of
  # interest interacts with, at its median.
  if (!is.null(trend)) {
    bent <- any(vapply(seq_along(rv), function (i)
      trend %in% rv[[i]] && !identical(gsub('`', '', rownames(fm)[[i]], fixed = TRUE), trend), logical(1) ))
    if (bent && is.null(gvals[[trend]])) gvals[[trend]] <- stats::median(data[[trend]])
  }
  else if (!is.null(glev)) {
    p <- setdiff(intersect(partners(gname), nums), names(gvals))
    if (length(p) > 1L)
      stop_input(
        '`', gname, '` is in interactions with several numeric variables (',
        name_list(p), '), so the differences between its levels depend on ',
        'all of them: say where to compare, as in `at = list(', p[[1]],
        ' = ..., ', p[[2]], ' = ...)`.', arg = 'at' )
    if (length(p)) gvals[[p]] <- stats::median(data[[p]])
  }

  if (!is.null(glev)) {
    p <- setdiff(intersect(partners(gname), facs), names(gvals))
    if (length(p))
      stop_input(
        '`', gname, '` is in an interaction with ', name_list(p), ', so the ',
        'differences between its levels depend on ', if (length(p) > 1L) 'their levels' else 'its level',
        ': choose ', if (length(p) > 1L) 'them' else 'it', ' with `at`, as in `at = list(', p[[1]],
        " = '", levels(data[[p[[1]]]])[[1]], "')`.", arg = 'at' )
  }


  #--------------------------------------------------------
  # Every combination of grid point, level, and the levels
  # of the categorical variables averaged over.
  #--------------------------------------------------------
  grid <- if (length(gvals)) expand.grid(gvals, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
          else data.frame(row.names = 1L)
  ng   <- nrow(grid)
  K    <- if (is.null(glev)) 1L else length(glev)
  avg  <- setdiff(facs, c(names(gvals), if (!is.null(glev)) gname))
  cb   <- expand.grid(
    c(list(.g = seq_len(ng), .k = seq_len(K)), lapply(stats::setNames(avg, avg), function (v) levels(data[[v]]))),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE )

  nd <- data.frame(row.names = seq_len(nrow(cb)))
  for (v in vars)
    nd[[v]] <- if (v %in% names(gvals))             grid[[v]][cb$.g]
               else if (!is.null(glev) && v == gname) factor(glev[cb$.k], levels = glev)
               else if (v %in% avg)                 factor(cb[[v]], levels = levels(data[[v]]))
               else                                 rep(mean(data[[v]]), nrow(cb))

  mm <- function (nd) {
    mf  <- tryCatch(
      stats::model.frame(des$terms, nd, xlev = attr(des$X, 'xlevels')),
      error = function (e) stop_input(
        'The model means need each variable of `formula` to be numeric or ',
        'categorical in `data`: ', conditionMessage(e), arg = 'formula' ))
    isf <- vapply(mf, is.factor, logical(1))
    ctr <- stats::setNames(rep(list('contr.treatment'), sum(isf)), names(mf)[isf])
    X   <- stats::model.matrix(des$terms, mf, contrasts.arg = if (length(ctr)) ctr)
    if (!identical(colnames(X), colnames(des$X)))
      stop_input('The model means could not be computed for `formula`.', arg = 'formula') # nocov
    X
  }

  if (is.null(trend)) X <- mm(nd)
  else {
    # The derivative along `trend`, by Richardson's extrapolation of
    # central differences: exact (to rounding) within a cubic piece of a
    # spline, and for polynomials of degree 4 or less.
    h  <- diff(range(data[[trend]])) * 1e-3
    x0 <- nd[[trend]]
    at_x <- function (s) { nd[[trend]] <- x0 + s * h; mm(nd) }
    X  <- (8 * (at_x(1) - at_x(-1)) - (at_x(2) - at_x(-2))) / (12 * h)
  }

  idx <- (cb$.g - 1L) * K + cb$.k
  R   <- rowsum(X, idx, reorder = TRUE) / tabulate(idx)
  attributes(R) <- list(dim = dim(R))

  for (v in names(grid)) if (is.factor(grid[[v]])) grid[[v]] <- as.character(grid[[v]])
  list(grid = grid, levels = glev, R = R, trend = trend)
}


# A contrast `l` of every metric's coefficients: list(est, se, dof). Only
# the coefficients it uses enter (so an aliased one elsewhere doesn't make
# it NaN); mixed models' degrees of freedom are Satterthwaite's.
lm_contrast <- function (l, coef, V, fit, dfres, mixed) {

  m  <- nrow(coef)
  nz <- which(l != 0)
  k  <- length(nz)
  if (!k) return (list(est = numeric(m), se = numeric(m), dof = if (mixed) rep(NaN, m) else dfres))  # nocov: no two levels of a grid share a design row

  ln  <- l[nz]
  quad <- function (A) drop(matrix(matrix(A[, nz, nz, drop = FALSE], m * k, k) %*% ln, m, k) %*% ln)
  est <- drop(coef[, nz, drop = FALSE] %*% ln)
  v   <- quad(V)

  if (mixed && !is.null(fit$kr_w)) d <- lmm_kr_df(l, fit)
  else if (mixed) {
    gt <- quad(fit$dvdt)
    gs <- 2 * v / fit$sigma
    A  <- fit$amat
    q  <- gt^2 * A[, 1] + 2 * gt * gs * A[, 2] + gs^2 * A[, 3]
    d  <- ifelse(q > 0, 2 * v^2 / q, NaN)
  }
  else d <- dfres

  list(est = est, se = sqrt(v), dof = d)
}


# Kenward-Roger's degrees of freedom of one contrast l b, per metric, of
# models with random slopes (V, the adjusted Var(b), gives its se): 2 (l'
# Phi l)^2 / (g' W g), g_k = l' Phi P_k Phi l, from C_alpha_lmm_slopes()'s
# vcov (Phi), kr_p and kr_w. (Kenward & Roger's for one contrast, whose F
# needs no scaling.)
lmm_kr_df <- function (l, fit) {
  nz <- which(l != 0)
  k  <- length(nz)
  m  <- nrow(fit$coef)
  if (!k) return (rep(NaN, m))  # nocov: as lm_contrast()
  ln   <- l[nz]
  quad <- function (A) drop(matrix(matrix(A[, nz, nz, drop = FALSE], m * k, k) %*% ln, m, k) %*% ln)
  v <- quad(fit$vcov)
  P <- dim(fit$vcov)[2]
  K <- dim(fit$kr_w)[2]
  g <- vapply(seq_len(K), function (t) quad(array(fit$kr_p[, , , t], c(m, P, P))), numeric(m))
  dim(g) <- c(m, K)
  q <- numeric(m)
  for (t in seq_len(K)) q <- q + g[, t] * rowSums(g * matrix(fit$kr_w[, , t], m, K))
  ifelse(is.finite(q) & q > 0, 2 * v^2 / q, NaN)
}


# t-tests of estimates against `mu`: list(t, p, lo, hi). One-sided tests
# get one-sided p-values and intervals, as t.test()'s.
lm_tstats <- function (est, se, dof, mu, alternative, conf_level) {
  tv <- (est - mu) / se
  switch(alternative,
    two.sided = {
      a <- (1 - conf_level) / 2
      list(t = tv, p = 2 * stats::pt(-abs(tv), dof),
           lo = est + se * stats::qt(a, dof), hi = est + se * stats::qt(1 - a, dof)) },
    less = list(t = tv, p = stats::pt(tv, dof),
                lo = est * 0 - Inf, hi = est + se * stats::qt(conf_level, dof)),
    greater = list(t = tv, p = stats::pt(tv, dof, lower.tail = FALSE),
                   lo = est - se * stats::qt(conf_level, dof), hi = est * 0 + Inf) )
}


# z-tests of estimates against `mu` (Wald's, with a normal reference):
# list(z, p, lo, hi), one-sided as lm_tstats().
lm_zstats <- function (est, se, mu, alternative, conf_level) {
  zv <- (est - mu) / se
  switch(alternative,
    two.sided = {
      a <- (1 - conf_level) / 2
      list(z = zv, p = 2 * stats::pnorm(-abs(zv)),
           lo = est + se * stats::qnorm(a), hi = est + se * stats::qnorm(1 - a)) },
    less = list(z = zv, p = stats::pnorm(zv),
                lo = est * 0 - Inf, hi = est + se * stats::qnorm(conf_level)),
    greater = list(z = zv, p = stats::pnorm(zv, lower.tail = FALSE),
                   lo = est - se * stats::qnorm(conf_level), hi = est * 0 + Inf) )
}


#------------------------------------------------------------------------------
# The means (or slopes) and pairs tables of lm_models().
#
# Returns list(means, pairwise (or NULL)).
#------------------------------------------------------------------------------
lm_emm_tables <- function (gr, metrics, coef, V, fit, dfres, mixed, sigma,
                           pairwise, emm, conf_level, p_method, wald = FALSE) {

  m    <- length(metrics)
  grid <- gr$grid
  ng   <- max(1L, nrow(grid))
  glev <- gr$levels
  K    <- if (is.null(glev)) 1L else length(glev)

  own <- c('metric', 'group', 'group1', 'group2', 'estimate', 'se', 'dof',
           't', 'z', 'ci_lower', 'ci_upper', 'cohen_d', 'p_value', 'p_adjusted')
  hit <- intersect(names(grid), own)
  if (length(hit))
    stop_input(
      'A variable `at` sets is named ', name_list(hit), ', a column name of ',
      'the result: rename that column of `data`.', arg = 'at' )

  gcols <- function (g) {
    if (!length(grid)) return (NULL)
    lapply(grid[g, , drop = FALSE], function (v) rep(v, m))
  }

  # Wald's are z-tests (no degrees of freedom), as emmeans' `lmer.df =
  # 'asymptotic'` and `df = Inf`.
  row <- function (l, extra) {
    if (wald) {
      s  <- lm_contrast(l, coef, V, fit, Inf, FALSE)
      zs <- lm_zstats(s$est, s$se, emm$mu, emm$alternative, conf_level)
      return (c(list(metric = metrics), extra,
        list(estimate = s$est, se = s$se, z = zs$z, ci_lower = zs$lo, ci_upper = zs$hi),
        if ('group1' %in% names(extra)) list(cohen_d = s$est / sigma),
        list(p_value = zs$p) ))
    }
    s  <- lm_contrast(l, coef, V, fit, dfres, mixed)
    ts <- lm_tstats(s$est, s$se, s$dof, emm$mu, emm$alternative, conf_level)
    c(list(metric = metrics), extra,
      list(estimate = s$est, se = s$se, dof = s$dof, t = ts$t,
           ci_lower = ts$lo, ci_upper = ts$hi),
      if ('group1' %in% names(extra)) list(cohen_d = s$est / sigma),
      list(p_value = ts$p) )
  }
  as_df <- function (x) data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)

  parts <- list()
  for (g in seq_len(ng)) for (k in seq_len(K)) {
    extra <- c(gcols(g), if (!is.null(glev)) list(group = rep(glev[[k]], m)))
    parts[[length(parts) + 1L]] <- as_df(row(gr$R[(g - 1L) * K + k, ], extra))
  }
  means <- alpha_nan(alpha_rows(parts))

  pw <- NULL
  if (pairwise) {
    combos <- utils::combn(K, 2L)
    parts  <- list()
    for (g in seq_len(ng)) for (j in seq_len(ncol(combos))) {
      a <- combos[1, j]
      b <- combos[2, j]
      extra <- c(gcols(g), list(group1 = rep(glev[[a]], m), group2 = rep(glev[[b]], m)))
      l <- gr$R[(g - 1L) * K + a, ] - gr$R[(g - 1L) * K + b, ]
      parts[[length(parts) + 1L]] <- as_df(row(l, extra))
    }
    pw <- alpha_nan(alpha_rows(parts))
    pw$p_adjusted <- alpha_adjust(pw$p_value, rep(seq_len(m), each = length(parts)), p_method)
  }

  list(means = means, pairwise = pw)
}
