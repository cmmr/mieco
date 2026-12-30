# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# first_differences(), first_distances(), volatility() and nmit(): ports of
# q2-longitudinal 2026.10.0's first-differences, first-distances,
# volatility and nmit actions (q2_longitudinal/_utilities.py:
# _first_differences(), _get_group_pairs(), _nmit(), _temporal_corr(),
# _temporal_distance(); q2_longitudinal/_vega_specs/volatility/data.py for
# the volatility chart's statistics), restructured for mieco (see
# plans/longitudinal.md). The chart's confidence intervals follow Vega's
# bootstrapCI() (vega-statistics), as src/core/longitudinal.c says, where the
# correlations of nmit() are computed.
#
# q2-longitudinal's notice:
#
#   Copyright (c) 2017-2026, QIIME 2 development team.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   1. Redistributions of source code must retain the above copyright
#      notice, this list of conditions and the following disclaimer.
#
#   2. Redistributions in binary form must reproduce the above copyright
#      notice, this list of conditions and the following disclaimer in the
#      documentation and/or other materials provided with the distribution.
#
#   3. Neither the name of the copyright holder nor the names of its
#      contributors may be used to endorse or promote products derived from
#      this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
#   HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
#   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
#   TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# From R/longitudinal.r, for the tests alone: README.md, here.

# The normalize() id of a function's `norm` argument, for the `norm` of
# its result (see ?mieco): NULL for 'none'. `norm` is the name given (or a
# prefix of it, any case), or the code validate_norm() makes of it.
norm_arg_id <- function (norm) {
  if (is.numeric(norm) && length(norm) == 1 && !is.na(norm))
    norm <- NORM_NAMES[[norm + 1L]]
  if (!is.character(norm) || length(norm) != 1 || is.na(norm)) return (NULL)
  id <- NORM_NAMES[pmatch(tolower(norm), NORM_NAMES)]
  if (is.na(id)) id <- tolower(norm)
  if (!identical(id, 'none')) id
}

# `subjects` and `states` of the samples in `inp`: list(subjects, states,
# states_col). With `subjects_ok`, `subjects` may be NULL.
long_meta <- function (inp, subjects, states, no_subjects, no_states, subjects_ok = FALSE) {

  if (no_states) states <- NULL
  if (no_subjects && !subjects_ok) subjects <- NULL

  if (is.character(subjects) && is.character(states) && length(subjects) == 1 &&
      length(states) == 1 && identical(subjects, states))
    stop_input('`subjects` and `states` must be different columns.', arg = 'subjects')

  sv <- if (!is.null(subjects) || !subjects_ok) long_var(subjects, 'subjects', inp)
  tv <- long_var(states, 'states', inp)

  st <- tv$val
  if (!is.numeric(st) || is.factor(st))
    stop_input('`states` must be numeric, such as days or visit numbers.', arg = 'states')
  if (!all(is.finite(st)))
    stop_input('`states` must be finite numbers.', arg = 'states')
  st <- as.double(st)

  if (length(unique(st)) < 2)
    stop_input('`states` must have at least two distinct values (every sample has ',
         format(st[[1]]), ').', arg = 'states')

  list(subjects = sv$val, states = st, states_col = tv$col)
}

#------------------------------------------------------------------------------
# volatility()'s numbers for each column of `ys` (samples x variables):
# each group at each state (`grp` a factor, `st` numeric), the mean of the
# non-NA values (in sample order), their number, and Vega's bootstrap
# interval; and over all samples the mean, SD (n - 1; 0 for one value) and
# the limits at 2 and 3 SDs.
#
# Cells are the (group, state) pairs that have samples, in group then state
# order, the same for every variable; cell k (0-based) of variable j draws
# from PCG stream base + (j - 1) * cells + k, base = stream_hi * 2^32
# (volatility(): 0).
#
# Returns list(means: data frame of variable (column index), group, state,
# mean, lower, upper, n; global: a matrix, one row per variable).
#------------------------------------------------------------------------------
long_vol_cells <- function (ys, st, grp, n_bootstraps, seed, alpha, stream_hi = NULL) {

  n     <- nrow(ys)
  st_u  <- sort(unique(st))
  cell  <- (as.integer(grp) - 1L) * length(st_u) + match(st, st_u)
  cells <- sort(unique(cell))
  nc    <- length(cells)
  o     <- order(cell, seq_len(n), method = 'radix')
  co    <- match(cell[o], cells)
  gi    <- (cells - 1L) %/% length(st_u) + 1L
  si    <- (cells - 1L) %%  length(st_u) + 1L

  vals <- vector('list', ncol(ys))
  cnt  <- vector('list', ncol(ys))
  for (j in seq_len(ncol(ys))) {
    y  <- ys[o, j]
    ok <- !is.na(y)
    vals[[j]] <- as.double(y[ok])
    cnt[[j]]  <- tabulate(co[ok], nc)
  }
  cnt  <- unlist(cnt)
  vals <- unlist(vals)
  pos  <- c(0L, cumsum(cnt))

  mean_v <- vapply(seq_along(cnt), function (k) {
    if (cnt[[k]] == 0) NA_real_ else core_sum(vals[seq_len(cnt[[k]]) + pos[[k]]]) / cnt[[k]]
  }, numeric(1))

  args <- c(n_bootstraps, seed, stream_hi)
  ci <- .Call(C_volatility_ci, vals, as.integer(pos), as.integer(args), alpha)

  means <- data.frame(
    variable = rep(seq_len(ncol(ys)), each = nc),
    group    = factor(levels(grp)[gi], levels = levels(grp))[rep(seq_len(nc), ncol(ys))],
    state    = rep(st_u[si], ncol(ys)),
    mean     = mean_v,
    lower    = ci[1, ],
    upper    = ci[2, ],
    n        = cnt )

  global <- t(vapply(seq_len(ncol(ys)), function (j) {
    yy <- ys[, j]
    yy <- as.double(yy[!is.na(yy)])
    gm <- if (length(yy)) core_sum(yy) / length(yy) else NA_real_
    gs <- if (length(yy) > 1) sqrt(core_sum((yy - gm)^2) / (length(yy) - 1)) else if (length(yy)) 0 else NA_real_
    c(mean = gm, sd = gs,
      lower_3sd = gm - 3 * gs, lower_2sd = gm - 2 * gs,
      upper_2sd = gm + 2 * gs, upper_3sd = gm + 3 * gs )
  }, numeric(6)))

  list(means = means, global = global)
}

# `v` as a factor, in long_levels()'s order.
long_factor <- function (v) {
  factor(as.character(v), levels = long_levels(v))
}

# The uniforms that volatility() draws for its cell `cell` (0-based) of
# `n` values: n_bootstraps x n of them, resample after resample, for tests
# of its intervals against a direct implementation of Vega's bootstrapCI().
volatility_details <- function (n, n_bootstraps, seed, cell) {
  .Call(C_rng_dist, as.integer(n * n_bootstraps), 1L, 0, as.integer(seed), cell)
}

# `data` checked and matched to the n samples (named `labels`): list(data,
# idx), or NULLs.
long_data <- function (data, labels, n, ref) {
  if (is.null(data)) return (list(data = NULL, idx = NULL))
  if (!is.data.frame(data) && !is.matrix(data))
    stop_input('`data` must be a data.frame.', arg = 'data')
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
  list(data = data, idx = match_rows(labels, n, rn, nrow(data), ref = ref))
}

# One per-sample variable (`subjects`, `states`, `groups`) of the samples
# in `inp` (from long_x() or long_data()): list(val, col (its column name
# in `data`, or NULL)). No NAs.
long_var <- function (v, arg, inp) {

  if (is.null(v))
    stop_input('`', arg, '` is required: one value per sample, or a column name of `data`.', arg = arg)

  val <- per_sample(v, arg, inp$data, inp$idx, inp$labels, inp$n, ref = inp$ref)
  col <- if (!is.null(inp$data) && is.character(v) && length(v) == 1 && v %in% names(inp$data)) v

  # An exception to ?mieco_missing: a sample is compared with its subject's
  # other samples, so none is left out.
  if (anyNA(val)) {
    bad <- if (is.null(inp$labels)) which(is.na(val)) else inp$labels[is.na(val)]
    stop_input(
      if (is.null(col)) paste0('Missing values (NA) in `', arg, '`')
      else paste0('Missing values (NA) in `data` column ', name_list(col)),
      ' for ', length(bad), ' sample', if (length(bad) > 1) 's', ': ', name_list(bad),
      '. A longitudinal method pairs each sample with its subject\'s other ',
      'samples, so it doesn\'t leave samples out: remove them from the input ',
      'first, or fill in the values.',
      arg = if (is.null(col)) arg else 'data', samples = bad, columns = if (is.null(col)) arg else col,
      class = 'mieco_na_error' )
  }

  list(val = val, col = col)
}

# The distinct subjects, in order: a factor's levels (those used), or sorted.
long_levels <- function (v) {
  if (is.factor(v)) return (levels(droplevels(v)))
  as.character(sort(unique(v), method = 'radix'))
}
