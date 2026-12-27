# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/alpha_clme.r, for the tests alone: README.md, here.

# alpha_clme() with given resampling indices (tests): `boot_index` is a
# (subjects + samples) x n_bootstraps integer matrix, 1-based, for one
# metric without missing values: each sample's draws of the random
# effects, then of the residuals, in place of the PCG draws.
alpha_clme_details <- function (
    x, formula = NULL, data = NULL, groups = NULL, term = NULL,
    patterns = c('increasing', 'decreasing'), nodes = NULL,
    statistic = c('williams', 'lrt'), var_equal = TRUE,
    n_bootstraps = 1000L, p_adjust = 'holm', conf_level = 0.95,
    seed = 0L, cpus = n_cpus(), boot_index = NULL ) {

  groups <- da_term(formula, groups, term)
  alpha_clme_fit(environment(), alpha_label(substitute(x)), boot_index)
}

# A numeric term of more values than this was probably not meant as groups.
CLME_MANY <- 10L

#------------------------------------------------------------------------------
# alpha_clme()'s work: the model, the patterns, the fits and bootstrap in C
# (src/core/alpha_clme.c), the tables.
#------------------------------------------------------------------------------
alpha_clme_fit <- function (env, xname, boot_index) {

  validate_cpus(env)
  validate_seed(env)
  conf_level <- alpha_conf_level(env$conf_level)
  var_equal  <- alpha_flag(env$var_equal, 'var_equal')
  statistic  <- clme_statistic(env$statistic)
  B          <- clme_n_bootstraps(env$n_bootstraps)
  p_method   <- clme_p_adjust(env$p_adjust)

  na_rule(env, 'x', c('formula', 'groups'))
  vals    <- alpha_values(env$x, xname)
  n       <- nrow(vals$X)
  samples <- vals$samples
  metrics <- vals$metrics


  #--------------------------------------------------------
  # `data` aligned with the samples; `groups` values as its
  # column `group`.
  #--------------------------------------------------------
  rnd     <- clme_random(env$formula)
  formula <- rnd$fixed
  groups  <- env$groups
  if (is.null(formula) && is.null(groups))
    stop_input(
      '`formula` or `groups` is required, such as `formula = ~ dose + age` ',
      'or `groups = "dose"`.', arg = 'formula' )

  data <- alpha_data(env$data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  }
  al <- if (!is.null(data)) data[idx, , drop = FALSE]

  if (!is.null(groups)) {
    if (!is.atomic(groups) || !is.null(dim(groups)))
      stop_input(
        '`groups` must be the name of a column of `data`, or a vector with ',
        'one value per sample.', arg = 'groups' )
    is_name <- is.character(groups) && length(groups) == 1L && !is.na(groups) &&
      !is.null(data) && groups %in% names(data)
    if (!is_name) {
      if (!is.null(formula))
        stop_input('`term` must name the term of interest: a column of `data` in `formula`.', arg = 'term')
      if (!is.null(data) && 'group' %in% names(data))
        stop_input(
          '`data` already has a column named "group": give `groups` as the ',
          'name of a column of `data`.', arg = 'data' )
      gv <- per_sample(groups, 'groups', data, idx, samples, n, ref = '`x`')
      if (is.null(al)) al <- data.frame(group = gv, stringsAsFactors = FALSE)
      else             al[['group']] <- gv
      groups <- 'group'
    }
    if (is.null(formula))
      formula <- text_formula(paste('~', name_code(groups)))
  }
  if (is.null(al))
    stop_input('`data` is required: a data.frame of sample metadata.', arg = 'data')

  # The formula's variables; the term of interest (`term`, else the first
  # term when it is a variable).
  first <- is.null(groups)
  tm    <- formula_model_or_null(formula, al)
  tl    <- tm$labels
  fvars <- tm$columns
  if (is.null(groups)) {
    if (is.null(tm)) formula_model(formula, al)   # Its error.
    if (length(tl) && label_name(tl[[1]]) %in% names(al)) groups <- label_name(tl[[1]])
    else
      stop_input(
        '`term` is required: the variable of `formula` whose levels are ',
        'ordered, such as `term = "dose"`.', arg = 'term' )
  }
  if (!is.null(tm) && !groups %in% fvars)
    stop_input('`term` must be a variable of `formula`: `', groups, '` is not.', arg = 'term')
  tcode <- name_code(groups)
  if (!is.null(tm) && !tcode %in% tl)
    stop_input('`', groups, '` must be a main effect of `formula`, as `~ ', tcode, ' + ...`.', arg = 'formula')
  if (!is.null(tm) && sum(tm$factors[match(tcode, tm$rows), ] > 0) > 1L)
    stop_input(
      '`', groups, '` must not be in an interaction: its levels\' means are ',
      'what the order constrains. For an order within groups, combine the ',
      'variables into one factor and give `patterns` as a matrix.', arg = 'formula' )

  vars <- intersect(unique(c(fvars, rnd$random)), names(al))
  # (na_rule() has left out the samples with NA in them.)
  if (anyNA(al[vars]))
    stop_input('Missing values (NA) in the variables of `formula`.', arg = 'data', class = 'mieco_na_error')  # nocov

  Y  <- vals$X
  rownames(al) <- samples


  #--------------------------------------------------------
  # The ordered term: its levels in order. Then the
  # covariates' columns (da_design()'s treatment coding),
  # without the term's and the intercept.
  #--------------------------------------------------------
  tv  <- al[[groups]]
  lev <- clme_levels(tv, groups)
  al[[groups]] <- factor(as.character(tv), levels = lev)
  K   <- length(lev)
  if (K < 2L)
    stop_input('`', groups, '` needs at least two levels; it has ', K, '.', arg = 'term')
  code <- as.integer(al[[groups]])
  empty <- lev[tabulate(code, K) == 0L]
  if (length(empty))
    stop_input(
      'Level', if (length(empty) > 1) 's', ' ', name_list(empty), ' of `', groups,
      '` ha', if (length(empty) > 1) 've' else 's', ' no samples: every level of the ',
      'order needs some. Drop unused levels (droplevels()) first.', arg = 'term' )
  mieco_step_levels(groups, lev)
  # (Said at once, and not when the bootstrap is over.)
  if (is.numeric(tv) && K > CLME_MANY)
    warning(
      '`', groups, '` has ', K, ' different values, and each of them is a group to put in order, which makes the bootstrap slow.',
      if (first) ' It was taken as the first term of `formula`: name the variable whose groups have an order with `term`.',
      ' For the trend of a number, use alpha_lm(); for fewer groups, cut().', call. = FALSE, immediate. = TRUE )

  # Its warning of a rank deficient design is an error here, below.
  des <- withCallingHandlers(
    da_design(formula, al, groups, samples, n, 'An order-restricted test'),
    warning = function (w)
      if (grepl('rank deficient', conditionMessage(w), fixed = TRUE)) invokeRestart('muffleWarning') )
  asg <- attr(des$X, 'assign')
  ti  <- match(tcode, attr(des$X, 'term.labels'))
  X2  <- des$X[, asg != 0L & asg != ti, drop = FALSE]
  cov_names <- colnames(X2)
  X2  <- unname(X2)
  attributes(X2) <- list(dim = dim(X2))
  storage.mode(X2) <- 'double'
  X1  <- outer(code, seq_len(K), '==') + 0
  if (la_rank(cbind(X1, X2)) < K + ncol(X2))
    stop_input(
      'The model\'s columns are not independent: a covariate is confounded ',
      'with `', groups, '`, or with another covariate.', arg = 'formula' )


  #--------------------------------------------------------
  # The random intercept; the residual variance groups.
  #--------------------------------------------------------
  sub <- NULL
  Q   <- 0L
  if (!is.null(rnd$random)) {
    if (!rnd$random %in% names(al))
      stop_input('Not found in `data`: ', name_list(rnd$random), arg = 'formula')
    sv  <- al[[rnd$random]]
    sub <- as.integer(sorted_factor(sv)) - 1L
    Q   <- max(sub) + 1L
    if (Q < 2L || !any(tabulate(sub + 1L, Q) > 1L))
      stop_input(
        'The random intercept `(1 | ', rnd$random, ')` needs at least two ',
        'subjects, and a subject with more than one sample.', arg = 'formula' )
  }
  vg <- if (!var_equal) code - 1L
  if (!var_equal && any(tabulate(code, K) < 2L))
    stop_input(
      'With `var_equal = FALSE`, every level of `', groups, '` needs at least ',
      'two samples, to estimate its own residual variance.', arg = 'var_equal' )


  #--------------------------------------------------------
  # The patterns.
  #--------------------------------------------------------
  pt <- clme_patterns(env$patterns, env$nodes, lev)


  #--------------------------------------------------------
  # Which metrics can be fitted: every level with a value
  # (two with var_equal = FALSE), more values than
  # coefficients, independent columns.
  #--------------------------------------------------------
  alpha_missing_warning(Y, metrics)
  P     <- K + ncol(X2)
  valid <- vapply(seq_along(metrics), function (j) {
    ok <- !is.na(Y[, j])
    tb <- tabulate(code[ok], K)
    good <- all(tb >= if (var_equal) 1L else 2L) && sum(ok) > P &&
      la_rank(cbind(X1, X2)[ok, , drop = FALSE]) == P &&
      length(unique(Y[ok, j])) > 1L
    if (good && Q > 0L) {
      st <- tabulate(sub[ok] + 1L, Q)
      good <- sum(st > 0L) >= 2L && any(st > 1L)
    }
    if (!good)
      warning(
        'Metric "', metrics[[j]], '" can\'t be fitted (too few samples left ',
        'in a level, or a single value): its results are NaN.', call. = FALSE )
    good
  }, logical(1))

  if (!is.null(boot_index)) {
    storage.mode(boot_index) <- 'integer'
    stopifnot(length(metrics) == 1L, !anyNA(Y), ncol(boot_index) == B, nrow(boot_index) == Q + n)
  }


  #--------------------------------------------------------
  # The fits and the bootstrap.
  #--------------------------------------------------------
  res <- .Call(
    C_alpha_clme, Y, code - 1L, X2, sub, vg, c(K, Q, if (var_equal) 1L else K),
    lapply(pt$list, function (p) list(A = p$A - 1L, B = p$B - 1L)),
    if (statistic == 'lrt') 0L else 1L, B, env$seed, boot_index, valid, env$cpus )
  valid <- valid & res$ok


  #--------------------------------------------------------
  # The tables.
  #--------------------------------------------------------
  M    <- length(metrics)
  win  <- res$winner
  stat <- vapply(seq_len(M), function (j) if (valid[[j]]) res$stat[j, win[[j]]] else NaN, 0)
  tol  <- function (v) v - 1e-9 * abs(v)
  pval <- vapply(seq_len(M), function (j) {
    if (!valid[[j]]) return (NaN)
    clme_share(res$boot_stat[j, ] >= tol(stat[[j]]))
  }, 0)

  out <- data.frame(
    metric  = metrics,
    pattern = ifelse(valid, pt$labels[ifelse(valid, win, 1L)], NA_character_),
    stat    = stat,
    p_value = pval,
    stringsAsFactors = FALSE )
  names(out)[[3]] <- if (statistic == 'lrt') 'lrt' else 'w'

  # The levels' means.
  z  <- core_qnorm(1 - (1 - conf_level) / 2)
  mi <- rep(seq_len(M), each = K)
  li <- rep(seq_len(K), M)
  ix <- cbind(mi, li)
  means <- data.frame(
    metric        = metrics[mi],
    group         = lev[li],
    estimate      = res$theta[ix],
    unconstrained = res$unconstrained[ix],
    null          = res$null[ix],
    se            = res$se[ix],
    ci_lower      = res$theta[ix] - z * res$se[ix],
    ci_upper      = res$theta[ix] + z * res$se[ix],
    stringsAsFactors = FALSE )

  # The winning pattern's individual tests.
  cons <- do.call(rbind, lapply(seq_len(M), function (j) {
    p <- pt$list[[if (valid[[j]]) win[[j]] else 1L]]
    r <- nrow(p$A)
    w <- if (valid[[j]]) res$ind[j, seq_len(r)] else rep(NaN, r)
    pv <- if (valid[[j]]) vapply(seq_len(r), function (i)
      clme_share(res$boot_ind[j, , i] >= tol(w[[i]])), 0) else rep(NaN, r)
    data.frame(
      metric   = rep(metrics[[j]], r),
      contrast = paste(lev[p$A[, 2]], '-', lev[p$A[, 1]]),
      estimate = res$theta[j, p$A[, 2]] - res$theta[j, p$A[, 1]],
      w        = w,
      p_value  = pv,
      stringsAsFactors = FALSE )
  }))
  cons$p_adjusted <- alpha_adjust(cons$p_value, match(cons$metric, metrics), p_method)
  rownames(cons) <- NULL

  # The covariates' estimates; what they add to the means at the
  # covariates' averages, where the plot draws them.
  coef   <- NULL
  offset <- NULL
  if (length(cov_names)) {
    p2 <- length(cov_names)
    mi <- rep(seq_len(M), each = p2)
    ci <- rep(K + seq_len(p2), M)
    coef <- data.frame(
      metric    = metrics[mi],
      covariate = rep(cov_names, M),
      estimate  = res$theta[cbind(mi, ci)],
      se        = res$se[cbind(mi, ci)],
      stringsAsFactors = FALSE )
    offset <- vapply(seq_len(M), function (j)
      core_sum(core_col_means(X2[!is.na(Y[, j]), , drop = FALSE]) * res$theta[j, K + seq_len(p2)]), 0)
  }

  nm <- function (v) stats::setNames(v, metrics)
  rv <- if (var_equal) nm(res$ssq[, 1]) else {
    m <- res$ssq
    dimnames(m) <- list(metrics, lev)
    m
  }
  nj <- colSums(!is.na(Y))
  for (a in c('means', 'cons', 'coef'))
    if (!is.null(get(a))) assign(a, alpha_nan(get(a)))

  alpha_result(
    out, 'alpha_clme',
    n_samples    = n,
    formula      = if (!is.null(rnd$random)) formula_with_random(des$formula, rnd$random) else des$formula,
    term         = groups,
    statistic    = statistic,
    patterns     = pt$matrices,
    n_bootstraps = B,
    p_value_bound = 1 / B,
    seed         = env$seed,
    p_adjust     = p_method,
    conf_level   = conf_level,
    var_equal    = if (!var_equal) FALSE,
    means        = means,
    constraints  = cons,
    coef         = coef,
    n            = nm(as.integer(nj)),
    resid_var    = rv,
    random       = rnd$random,
    random_var   = if (Q > 0L) nm(res$tsq),
    n_iters      = nm(res$iterations),
    values       = list(
      x      = alpha_x(Y, metrics),
      groups = al[[groups]],
      name   = groups,
      offset = if (!is.null(offset)) nm(offset) ))
}

# How many of the bootstrap's comparisons are TRUE, of those that can be made.
clme_share <- function (hit) sum(hit, na.rm = TRUE) / sum(!is.na(hit))

# `formula`'s random intercept: at most one, `(1 | subject)`.
clme_random <- function (formula) formula_random(formula, slopes = FALSE)

# `statistic`: 'williams' (the default) or 'lrt'.
clme_statistic <- function (v) {
  if (is.character(v) && identical(v, c('williams', 'lrt'))) return ('williams')
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% c('williams', 'lrt'))
    stop_input("`statistic` must be 'williams' or 'lrt'.", arg = 'statistic')
  v
}

clme_n_bootstraps <- function (v) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v %% 1 != 0 || v < 1 || v > 1e5)
    stop_input('`n_bootstraps` must be a whole number from 1 to 1e5.', arg = 'n_bootstraps')
  as.integer(v)
}

clme_p_adjust <- function (v) {
  opts <- stats::p.adjust.methods
  m <- if (is.character(v) && length(v) == 1L && !is.na(v)) pmatch(v, opts) else NA_integer_
  if (is.na(m))
    stop_input(
      '`p_adjust` must be one of ', paste0("'", opts, "'", collapse = ', '),
      ' (see stats::p.adjust()).', arg = 'p_adjust' )
  opts[[m]]
}

# The ordered levels of the term: a factor's levels (in their order), or a
# numeric variable's sorted values. Character and logical values have no
# order to test.
clme_levels <- function (v, name) {
  if (is.factor(v)) return (levels(v))
  if (is.numeric(v)) return (as.character(sort(unique(v))))
  stop_input(
    '`', name, '` must be a factor, whose levels are in the order to test, or ',
    'numeric; it is ', class(v)[[1]], '. Make it a factor with its levels in ',
    'order, such as `factor(dose, levels = c("none", "low", "high"))`.', arg = 'term' )
}

#------------------------------------------------------------------------------
# The patterns: names, constraint matrices, or a list of either. Returns
# list(list (each list(A, B): r x 2 and b x 2 1-based level indices,
# lesser then greater), labels, matrices (each r x K, rows of C theta >= 0,
# named by label)).
#
# Names: 'increasing', 'decreasing', 'umbrella' (the node the peak),
# 'valley' (the node the lowest), 'tree' (every level at least the node),
# 'tree_decreasing' (every level at most the node). The nodal patterns
# take `nodes` (level names or indices); NULL is every inner level for
# umbrellas and valleys, the first level for trees.
#------------------------------------------------------------------------------
CLME_PATTERNS <- c('increasing', 'decreasing', 'umbrella', 'valley', 'tree', 'tree_decreasing')

clme_patterns <- function (patterns, nodes, lev) {

  K <- length(lev)
  bad <- function ()
    stop_input(
      '`patterns` must be names (', paste0('"', CLME_PATTERNS, '"', collapse = ', '),
      '), a constraint matrix with a column per level of the term, or a list ',
      'of these.', arg = 'patterns' )
  if (is.null(patterns) || !length(patterns)) bad()
  items <- if (is.matrix(patterns)) list(patterns)
           else if (is.character(patterns)) as.list(patterns)
           else if (is.list(patterns)) patterns
           else bad()
  inames <- names(items)
  if (is.null(inames)) inames <- rep('', length(items))

  # Nodes, as level indices.
  node_idx <- NULL
  if (!is.null(nodes)) {
    node_idx <- if (is.character(nodes)) match(nodes, lev)
                else if (is.numeric(nodes) && all(nodes %% 1 == 0, na.rm = TRUE)) as.integer(nodes)
                else NA_integer_
    if (!length(nodes) || anyNA(node_idx) || any(node_idx < 1L | node_idx > K))
      stop_input(
        '`nodes` must be levels of the term (', name_list(lev), ') or their ',
        'numbers, 1 to ', K, '.', arg = 'nodes' )
    node_idx <- unique(node_idx)
  }

  # `nodes` with patterns that have none is a mistake.
  nodal <- vapply(items, function (p) is.character(p) && any(p %in% CLME_PATTERNS[-(1:2)]), logical(1))
  if (!is.null(nodes) && !any(nodal))
    stop_input(
      '`nodes` is only used with the patterns "umbrella", "valley", "tree" ',
      'and "tree_decreasing".', arg = 'nodes' )

  out <- list(); labels <- character(0)
  add <- function (A, B, label) {
    out[[length(out) + 1L]] <<- list(A = A, B = B)
    labels <<- c(labels, label)
  }
  for (i in seq_along(items)) {
    p <- items[[i]]
    if (is.character(p) && length(p) == 1L && !is.na(p)) {
      if (!p %in% CLME_PATTERNS) bad()
      if (p %in% c('increasing', 'decreasing')) {
        A <- cbind(seq_len(K - 1L), 2:K)
        B <- cbind(1L, K)
        if (p == 'decreasing') { A <- A[, 2:1, drop = FALSE]; B <- B[, 2:1, drop = FALSE] }
        add(A, B, if (nzchar(inames[[i]])) inames[[i]] else p)
        next
      }
      umb <- p %in% c('umbrella', 'valley')
      nd  <- if (!is.null(node_idx)) node_idx else if (umb) seq_len(K)[-c(1L, K)] else 1L
      if (!length(nd))
        stop_input(
          'An umbrella or valley needs a level between the first and the ',
          'last: the term has ', K, ' levels. Give `nodes`, or use ',
          '"increasing" or "decreasing".', arg = 'patterns' )
      for (c0 in nd) {
        if (umb) {
          # Rises to the node, then falls (an umbrella).
          A <- rbind(
            if (c0 > 1L) cbind(seq_len(c0 - 1L), 2:c0),
            if (c0 < K) cbind((c0 + 1L):K, c0:(K - 1L)) )
          B <- rbind(if (c0 > 1L) c(1L, c0), if (c0 < K) c(K, c0))
          if (p == 'valley') { A <- A[, 2:1, drop = FALSE]; B <- B[, 2:1, drop = FALSE] }
        }
        else {
          others <- seq_len(K)[-c0]
          A <- cbind(c0, others)
          if (p == 'tree_decreasing') A <- A[, 2:1, drop = FALSE]
          B <- A
        }
        storage.mode(A) <- 'integer'; storage.mode(B) <- 'integer'
        lab <- if (nzchar(inames[[i]])) inames[[i]] else paste0(p, ' (', lev[[c0]], ')')
        if (nzchar(inames[[i]]) && length(nd) > 1L) lab <- paste0(lab, ' (', lev[[c0]], ')')
        add(A, B, lab)
      }
      next
    }
    if (is.numeric(p) && is.matrix(p)) {
      if (!is.null(colnames(p)) && setequal(colnames(p), lev) && ncol(p) == K)
        p <- p[, lev, drop = FALSE]
      ok <- ncol(p) == K && nrow(p) >= 1L && all(is.finite(p)) &&
        all(apply(p, 1, function (r) sum(r == 1) == 1L && sum(r == -1) == 1L && sum(r != 0) == 2L))
      if (!ok)
        stop_input(
          'A pattern given as a matrix needs a column per level of the term (',
          K, '), in its order, and rows that each hold one 1 (the level ',
          'constrained to be larger) and one -1 (the smaller), the rest 0.', arg = 'patterns' )
      A <- cbind(apply(p, 1, function (r) which(r == -1)), apply(p, 1, function (r) which(r == 1)))
      storage.mode(A) <- 'integer'
      add(A, A, if (nzchar(inames[[i]])) inames[[i]] else paste0('pattern', i))
      next
    }
    bad()
  }
  labels <- make.unique(labels, sep = ' ')
  names(out) <- labels

  matrices <- lapply(out, function (p) {
    C <- matrix(0, nrow(p$A), K, dimnames = list(NULL, lev))
    C[cbind(seq_len(nrow(p$A)), p$A[, 1])] <- -1
    C[cbind(seq_len(nrow(p$A)), p$A[, 2])] <- 1
    C
  })
  list(list = out, labels = labels, matrices = matrices)
}
