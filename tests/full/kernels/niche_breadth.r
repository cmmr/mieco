# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# niche_breadth(), niche_breadth_test() and niche_breadth_community():
# Levins' niche breadth and its relatives (Levins 1968; Hurlbert 1978;
# Feinsinger et al. 1981), the generalist / specialist classification by a
# null model (as EcolUtils' spec.gen() does it), and the community mean,
# with src/core/niche_breadth.c and the count null models of src/null_models.c.
#
# The indices (B, its standardized form B_A, Shannon breadth), states as
# groups of samples with their values averaged, and the abundance-weighted
# community mean follow EcoNiche 1.0.3's niche_width_calc(),
# levins_calc_binned() and levins_calc_group() (Shuotao Zhou; notice
# below), restructured for mieco, see plans/niche_breadth.md: samples are
# normalized by `norm` (EcoNiche: none in niche_width_calc(), relative
# abundances in levins_calc_binned()), features are not filtered (EcoNiche
# drops those below min_occ and min_abund), and states come from `groups`
# rather than bins of an axis. spaa, MicroNiche, EcolUtils (no licence) and
# vegan were used only through their documentation and outputs.
#
# EcoNiche's notice (its LICENSE file, with the MIT licence it refers to):
#
#   YEAR: 202
#   COPYRIGHT HOLDER: Shuotao Zhou
#
#   Permission is hereby granted, free of charge, to any person obtaining a
#   copy of this software and associated documentation files (the
#   "Software"), to deal in the Software without restriction, including
#   without limitation the rights to use, copy, modify, merge, publish,
#   distribute, sublicense, and/or sell copies of the Software, and to
#   permit persons to whom the Software is furnished to do so, subject to
#   the following conditions:
#
#   The above copyright notice and this permission notice shall be included
#   in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
#   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
#   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#
# From R/niche_breadth.r, for the tests alone: README.md, here.

# Per-sample normalizations (src/core/niche_breadth.c's codes).
NICHE_NORMS <- c(none = 0L, percent = 1L, chord = 2L, hellinger = 3L, binary = 4L)

# Null models (src/null_models.c's codes), and accepted spellings.
NICHE_NULL_MODELS <- c(quasiswap_count = 1L, r2dtable = 0L)

NICHE_NULL_ALIASES <- c(quasiswap = 'quasiswap_count', quasiswapcount = 'quasiswap_count')

# The memory for the n_draws x features null values, in bytes, beyond which
# features are processed in blocks (each drawing the same null tables).
NICHE_MEM_LIMIT <- 256 * 2^20

# niche_breadth_test(), with internal hooks:
#   null_tables  A list of null tables (samples x features, the dimensions
#                of `counts` after `margin`, every sample), used instead of
#                drawing; n_draws is then their number.
#   mem_limit    Bytes for the null values before features go in blocks.
#   keep         Also return the null values (n_draws x features), as
#                attribute `null`.
niche_test_core <- function (
    counts, index = 'levins_std', groups = NULL, data = NULL, resources = NULL,
    norm = 'percent', null_model = 'quasiswap_count', n_draws = 1000L,
    conf_level = 0.95, margin = 1L, seed = 0L, cpus = n_cpus(),
    null_tables = NULL, mem_limit = NICHE_MEM_LIMIT, keep = FALSE ) {

  index <- niche_match(index, names(NICHE_INDICES), '`index`')
  null_model <- niche_match(
    null_model, names(NICHE_NULL_MODELS), '`null_model`', aliases = NICHE_NULL_ALIASES )

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')
  conf_level <- as.double(conf_level)

  if (!is.null(null_tables)) n_draws <- length(null_tables)
  if (!is.numeric(n_draws) || length(n_draws) != 1L || is.na(n_draws) ||
      n_draws < 1 || n_draws > .Machine$integer.max || n_draws %% 1 != 0)
    stop_input('`n_draws` must be a whole number of at least 1.', arg = 'n_draws')
  n_draws <- as.integer(n_draws)
  validate_seed()

  info <- niche_input(whole = TRUE)
  if (as.double(info$n_used) * length(info$features) > .Machine$integer.max)  # nocov start
    stop_input('`counts` has too many cells (samples x features) for the null tables.', arg = 'counts')  # nocov end

  if (!is.null(null_tables)) {
    dims <- c(info$n_all, length(info$features))
    null_tables <- lapply(null_tables, function (m) {
      m <- as.matrix(m)
      if (!identical(as.integer(dim(m)), as.integer(dims)) || !is.numeric(m))
        stop_input('Each null table must be a numeric ', dims[[1]], ' x ', dims[[2]], ' matrix.')
      storage.mode(m) <- 'double'
      m
    })
  }

  probs <- c((1 - conf_level) / 2, (1 + conf_level) / 2)
  st <- .Call(
    C_niche_breadth_test, info$counts, info$margin, info$norm, info$state,
    info$K, info$q, match(index, names(NICHE_INDICES)) - 1L,
    NICHE_NULL_MODELS[[null_model]], n_draws, seed, null_tables, probs,
    as.double(mem_limit), isTRUE(keep), info$cpus )

  if (st$n_failed > 0)  # nocov start: no such table is known
    warning(
      'The fill of ', st$n_failed, ' of ', n_draws, ' null tables could not ',
      'be restored to the observed one (no 2 x 2 move changed it in ',
      'a long run); they are used as they are.', call. = FALSE )  # nocov end

  obs <- st$obs
  mu  <- st$null_mean
  sdv <- st$null_sd
  z   <- ifelse(!is.na(sdv) & sdv > 1e-12 * abs(mu), (obs - mu) / sdv, NA_real_)
  p   <- pmin(1, 2 * (pmin(st$n_ge, st$n_le) + 1) / (st$n_used + 1))

  tol <- function (b) 1e-12 * pmax(abs(obs), abs(b))
  cls <- ifelse(
    is.na(obs) | is.na(st$lower), NA_character_,
    ifelse(
      st$lower - obs > tol(st$lower), 'specialist',
      ifelse(obs - st$upper > tol(st$upper), 'generalist', 'neutral') ) )

  nb <- .Call(
    C_niche_breadth, info$counts, info$margin, info$norm, info$state,
    info$K, info$q, info$cpus )

  res <- data.frame(
    feature    = info$features,
    total      = nb$total,
    occurrence = as.integer(nb$occurrence),
    obs        = obs,
    null_mean  = mu,
    null_sd    = sdv,
    lower      = st$lower,
    upper      = st$upper,
    z          = z,
    p_value    = p,
    class      = factor(cls, levels = c('specialist', 'neutral', 'generalist')),
    stringsAsFactors = FALSE )

  res <- niche_attrs(res, 'niche_breadth_test', info, index, 'niche_breadth_test')
  attr(res, 'index')      <- index
  attr(res, 'null_model') <- null_model
  attr(res, 'n_draws')    <- n_draws
  attr(res, 'conf_level') <- conf_level
  if (isTRUE(keep)) {
    nul <- st$null
    colnames(nul) <- info$features
    attr(res, 'null') <- nul
  }
  set_mieco(res)  # `.mieco` last
}

#------------------------------------------------------------------------------
# Matches `x` (lower-cased, with '.', '_' and spaces dropped) to `choices`
# (or `aliases`, a named vector of choices). `several`: more than one.
#------------------------------------------------------------------------------
niche_match <- function (x, choices, arg, several = FALSE, aliases = NULL) {

  if (!is.character(x) || length(x) == 0 || anyNA(x) || (!several && length(x) != 1L))
    stop_input(
      arg, ' must be ', if (several) 'one or more of ' else 'one of ',
      paste0('"', choices, '"', collapse = ', '), '.' )

  key  <- function (s) gsub('[._ ]', '', tolower(s))
  keys <- c(stats::setNames(choices, key(choices)), aliases)
  out  <- unname(keys[key(x)])
  if (anyNA(out))
    stop_input(
      arg, ' must be ', if (several) 'one or more of ' else 'one of ',
      paste0('"', choices, '"', collapse = ', '), ', not ',
      name_list(x[is.na(out)]), '.' )
  unique(out)
}

# Checks a table's values: numeric, finite, >= 0, and (whole) whole numbers.
niche_values <- function (counts, what, whole) {

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input(what, ' must be numeric.')
  if (!all(is.finite(vals)))
    stop_input(what, ' must not contain NA, NaN, or infinite values.')
  if (any(vals < 0))
    stop_input(what, ' must not contain negative values.')
  if (whole && any(vals != round(vals)))
    stop_input(
      what, ' must be counts (whole numbers), not proportions: the null ',
      'tables move individual reads.' )
  counts
}

#------------------------------------------------------------------------------
# Checks the arguments of niche_breadth() and niche_breadth_test() (in the
# caller's environment, as validate_*() do). Returns list(counts, margin,
# cpus, norm (code), norm_name, state (per sample: 0 .. K - 1, or -1), K,
# states (their labels), q (NULL or K values), features, n_all, n_used).
#------------------------------------------------------------------------------
niche_input <- function (whole, env = parent.frame()) {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', 'groups')
  validate_cpus(env)

  counts <- niche_values(env$counts, '`counts`', whole)
  margin <- env$margin

  norm <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) ||
      !tolower(norm) %in% names(NICHE_NORMS))
    stop_input(
      '`norm` must be one of ', paste0('"', names(NICHE_NORMS), '"', collapse = ', '),
      '.', arg = 'norm' )
  norm <- tolower(norm)

  smp <- count_samples(counts, margin)
  fts <- count_samples(counts, 3L - margin)
  n   <- smp$n
  features <- if (is.null(fts$labels)) as.character(seq_len(fts$n)) else fts$labels

  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(smp$labels, n, rn, nrow(data), ref = '`counts`')
  }

  # Samples with no counts are left out.
  depth <- sample_totals(counts, margin)
  keep  <- depth > 0
  if (!any(keep))
    stop_input('Every sample in `counts` is empty (no counts).')
  if (!all(keep))
    warning(
      'Left out ', sum(!keep), ' sample', if (sum(!keep) == 1) '' else 's',
      ' with no counts: ', name_list(if (is.null(smp$labels)) which(!keep) else smp$labels[!keep]),
      '.', call. = FALSE )

  groups <- env$groups
  if (is.null(groups)) {
    state  <- ifelse(keep, cumsum(keep) - 1L, -1L)
    labels <- if (is.null(smp$labels)) as.character(seq_len(n)) else smp$labels
    states <- labels[keep]
  }
  else {
    g <- per_sample(groups, 'groups', data, idx, smp$labels, n, ref = '`counts`')
    f <- if (is.factor(g)) name_na_level(g) else sorted_factor(g)
    f <- droplevels(f[keep])
    if (nlevels(f) == 0)
      stop_input('No sample with counts has a group: every value of `groups` is NA.', arg = 'groups', class = 'mieco_na_error')  # nocov: na_rule() stops when every sample's group is NA
    state  <- rep(-1L, n)
    state[keep] <- ifelse(is.na(f), -1L, as.integer(f) - 1L)
    states <- levels(f)
  }
  K <- length(states)

  q <- niche_resources(env$resources, states)

  list(
    counts = counts, margin = margin, cpus = env$cpus,
    norm = NICHE_NORMS[[norm]], norm_name = norm,
    state = as.integer(state), K = K, states = states, q = q,
    features = features, n_all = n, n_used = sum(state >= 0L) )
}

# `resources` as K values summing to 1, in the order of `states`; NULL for
# equal ones.
niche_resources <- function (resources, states) {

  if (is.null(resources)) return (NULL)
  K <- length(states)
  if (is.array(resources) && length(dim(resources)) == 1L)   # from tapply()
    resources <- stats::setNames(as.vector(resources), names(resources))
  if (!is.numeric(resources) || !is.null(dim(resources)) || anyNA(resources) ||
      !all(is.finite(resources)) || any(resources <= 0))
    stop_input('`resources` must be positive numbers, one per state.', arg = 'resources')

  if (!is.null(names(resources))) {
    i <- match(states, names(resources))
    if (anyNA(i))
      stop_input(
        '`resources` has no value for state', if (sum(is.na(i)) > 1) 's', ' ',
        name_list(states[is.na(i)]), '.', arg = 'resources' )
    resources <- resources[i]
  }
  else if (length(resources) != K) {
    stop_input(
      '`resources` must have one value per state (', K, '), or be named by ',
      'state.', arg = 'resources' )
  }
  as.double(resources) / core_sum(resources)
}

# Sets a result's attributes and `.mieco`, with the `norm` it applied.
niche_attrs <- function (res, method, info, index, cls) {
  attr(res, 'method')   <- method
  attr(res, 'n_states') <- info$K
  attr(res, 'norm')     <- info$norm_name
  if (any(c('hurlbert', 'feinsinger') %in% index)) {
    q <- if (is.null(info$q)) rep(1 / info$K, info$K) else info$q
    attr(res, 'resources') <- stats::setNames(q, info$states)
  }
  new_mieco(
    res, c(cls, 'features'), base = 'data.frame',
    norm = if (!identical(info$norm_name, 'none')) info$norm_name )
}

# Null tables from `counts` (samples x features), for the tests: a list of
# n_draws integer matrices.
niche_null_tables <- function (counts, null_model = 'quasiswap_count', n_draws = 1L, seed = 0L) {
  null_model <- niche_match(
    null_model, names(NICHE_NULL_MODELS), '`null_model`', aliases = NICHE_NULL_ALIASES )
  storage.mode(counts) <- 'double'
  .Call(C_count_null_tables, counts, 1L, NICHE_NULL_MODELS[[null_model]],
        as.integer(n_draws), as.integer(seed))
}
