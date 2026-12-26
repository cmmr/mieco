# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Ported from gemelli 0.0.13 (gemelli/ctf.py: ctf(), ctf_helper(),
# ctf_table_processing(), tensals_helper(); gemelli/preprocessing.py:
# build; gemelli/factorization.py: TensorFactorization), which carries this
# notice:
#
#   BSD 3-Clause License
#
#   Copyright (c) 2019, Cameron Martino
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#   * Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright notice,
#     this list of conditions and the following disclaimer in the documentation
#     and/or other materials provided with the distribution.
#
#   * Neither the name of the copyright holder nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#   FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
#   CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
#   OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
#   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



#' Compositional Tensor Factorization (CTF)
#'
#' Ordinates the **subjects** of a study with repeated measures (time
#' points, or other conditions, of the same subjects): compositional tensor
#' factorization (Martino et al. 2021), as gemelli's `ctf()` and QIIME 2's
#' `gemelli ctf` run it. The samples are arranged in a tensor of subjects
#' \eqn{\times} features \eqn{\times} states, robust-clr transformed, and
#' factorized by a CP (PARAFAC) decomposition that treats zeros and the
#' missing samples as missing values, as [rpca()] does for a table. It
#' separates the differences **between subjects** (a subject ordination,
#' with feature loadings) from the **changes over states** (state loadings,
#' and each subject's trajectory), which an ordination of all the samples
#' confounds.
#'
#' @inheritParams rpca
#'
#' @param counts   A numeric matrix of counts (samples \eqn{\times} features,
#'        or features \eqn{\times} samples with `margin = 2`), or any of the
#'        other objects listed in "Input Types": every sample of every
#'        subject, at every state.
#'
#' @param subjects   Which subject each sample comes from: a vector with one
#'        value per sample, or the name of a column of `data` (gemelli's
#'        `individual_id_column`).
#'
#' @param states   The state (time point, or other condition) of each sample:
#'        a vector with one value per sample, or the name of a column of
#'        `data` (gemelli's `state_column`). Numbers, text or a factor; their
#'        order (numeric, alphabetical, or the factor's levels) is the order
#'        of the results, but plays no part in the factorization.
#'
#' @param data   A data frame of sample metadata with a row per sample,
#'        matched to the samples by row name (or else in the same order),
#'        when `subjects` or `states` name its columns; or an rbiom or
#'        phyloseq object, whose sample data is used. Samples with a missing
#'        value in `subjects` or `states` are left out (see
#'        [mieco_missing]). Default: `NULL`
#'
#' @param n_axes   The rank of the factorization (gemelli's
#'        `n_components`), which is also the number of axes returned: a
#'        whole number from 1 to 10, and at most the largest of the numbers
#'        of subjects, features and states. Default: `3`
#'
#' @param max_iters   The most iterations of alternating least squares
#'        (gemelli's `max_iterations_als`). Default: `25`
#'
#' @param max_power_iters   The most iterations of the power method from
#'        each random start (gemelli's `max_iterations_rptm`). Default: `25`
#'
#' @param n_starts   The number of random starts of the power method, for
#'        each component (gemelli's `n_initializations`). Default: `25`
#'
#' @param tol   Alternating least squares stops when the relative error of
#'        the model, \eqn{\|T - \mathrm{mask} \odot \hat{T}\| / \|T\|} over
#'        the observed values, is below `tol` (gemelli's `tol_als`). With
#'        real data the error stays well above it, and all `max_iters`
#'        iterations are run. Default: `1e-7`
#'
#' @return A numeric matrix with one row per **subject** and one column per
#'   axis, named `"PC1"`, `"PC2"`, etc. (as gemelli's subject biplot), as
#'   described in "Ordination result" below. Its attributes:
#'
#'   * `method`: `"ctf"`.
#'   * `eig`, `prop`, `trace`: as [rpca()]'s, from the subject ordination:
#'     `eig` is \eqn{s^2 / (n - 1)} for \eqn{n} subjects, and `prop` is
#'     \eqn{s^2 / \sum s^2} over the axes (see "Differences from gemelli").
#'   * `loadings`: One row per feature and one column per axis: the
#'     unit-length feature loadings of the subject biplot.
#'   * `state_loadings`: One row per state and one column per component
#'     of the factorization: the unit-length state factors.
#'   * `trajectories`: A data frame with one row per sample: `sample`,
#'     `subject`, `state`, and one column per component (`PC1`, ...):
#'     the product of the subject's and the state's factors, centred over
#'     the (subject, state) cells that have samples. Each subject's rows
#'     are its trajectory over the states.
#'   * `feature_trajectories`: A data frame with one row per feature and
#'     state: `feature`, `state` and one column per component, the product
#'     of the feature's and the state's factors, centred.
#'   * `dm`: A `dist` object: the Euclidean distances between the samples'
#'     rows of `trajectories` (gemelli's distance matrix).
#'   * `factors`: The CP decomposition itself: a list of `lambda` (the
#'     eigenvalues, decreasing), and the factor matrices `subjects`,
#'     `features` and `states` (one column per component).
#'   * `cost`: The relative error of the model after each iteration of
#'     alternating least squares (see `tol`).
#'   * `n_iters`: The number of iterations run.
#'
#' @details
#'
#' **Method**
#'
#' 1. **Filtering**, as by [rpca()] (including dropping samples with a
#'    single non-zero feature, with a warning).
#' 2. **The tensor.** Samples of the same subject at the same state are
#'    averaged (their counts, after filtering), with a warning. Each sample is robust-clr
#'    transformed (zeros are missing) and becomes the subject's fiber at
#'    its state; subjects without a sample at a state have that fiber
#'    missing. Features are ordered by decreasing total count (ties by
#'    name), and subjects and states by increasing total count of their
#'    samples (ties in their order in the results). These orders only
#'    decide which random numbers each one is given in step 3.
#' 3. **Initialization** by the robust tensor power method (Anandkumar et
#'    al. 2014), as modified by gemelli: for each component, `n_starts`
#'    random starts from numpy's `RandomState(42)` (the Mersenne Twister,
#'    re-seeded for every component, so every component has the same
#'    starts), each refined by `max_power_iters` power iterations, and the
#'    one with the largest eigenvalue kept.
#' 4. **Alternating least squares** over the observed values: each
#'    component in turn, its subject, feature and state factors fitted to
#'    what the other components leave; the state factor is normalized to
#'    unit length and its length is the component's eigenvalue
#'    \eqn{\lambda}. Components are then sorted by decreasing
#'    \eqn{\lambda}.
#' 5. **The subject biplot**: the PCA of \eqn{A\,\mathrm{diag}(\lambda)\,B^T}
#'    (subjects \eqn{\times} features, from the subject factors \eqn{A}
#'    and feature factors \eqn{B}, both centred), as for [rpca()]: scores
#'    \eqn{u\,\mathrm{diag}(s)}, loadings \eqn{v}.
#' 6. **Trajectories** and distances from the factors (see "Value").
#'
#' The biplot's axes are principal axes of the subjects' part of the model,
#' and are not the components of the factorization: `PC1` of the biplot is
#' not `PC1` of `state_loadings` and `trajectories` (gemelli's names, for
#' the components in order of \eqn{\lambda}). The eigenvalues \eqn{\lambda}
#' are all close to 1, because the subject and feature factors carry the
#' components' size; their order says little about the components'
#' importance.
#'
#' `ctf()` takes subjects and states besides the table, so it is called
#' directly rather than through [count_ord()].
#'
#'
#' **Relation to gemelli's results**
#'
#' gemelli reports the subject biplot's singular values \eqn{s} as its
#' "eigenvalues", and the scores divided by them as its subject
#' coordinates: `sweep(ord, 2, sqrt(attr(ord, 'eig') * (n - 1)), '/')`, for
#' \eqn{n} subjects. gemelli's state biplot is `state_loadings` with these
#' feature loadings; its subject and feature trajectories are
#' `trajectories` (named by sample) and `feature_trajectories`.
#'
#'
#' **Speed and memory**
#'
#' The tensor is never formed: every step works from the observed values,
#' because the terms subtracted from the tensor are rank one. The power
#' method shares the random starts among the threads, and the passes of
#' alternating least squares over the observed values are threaded too;
#' results are identical for any `cpus`. `feature_trajectories` has a row
#' for every feature and state, the largest part of the result when there
#' are many states. On 1,000 samples (250 subjects at 4 states, 1,000
#' features with a fifth of their counts non-zero), with the defaults,
#' `ctf()` took 1.9 seconds on one thread, and gemelli 0.0.13 94 seconds
#' (0.25 and 8.8 seconds for 200 samples).
#'
#'
#' **Differences from gemelli**
#'
#' `ctf()` is a port of `gemelli.ctf.ctf()` (gemelli 0.0.13). Its
#' factorization (eigenvalues and factors), trajectories and distances agree
#' with gemelli's to about \eqn{10^{-10}} on the package's test data. Where
#' gemelli is mistaken, `ctf()` corrects it, and its subject biplot then
#' agrees with gemelli's computation with the correction applied:
#'
#' * **Subject and feature labels.** gemelli sorts the rows of the subject
#'   and feature factors by their first column before the biplot, but
#'   labels the result's rows in the original order, so its subject
#'   coordinates and feature loadings are attached to the wrong subjects
#'   and features. `ctf()` keeps the rows in place.
#' * **Eigenvalues paired with the wrong components.** gemelli sorts the
#'   eigenvalues in decreasing order but the factors' columns in increasing
#'   order, and so builds the biplot's matrix with each component's factors
#'   weighted by another's eigenvalue. `ctf()` pairs them.
#' * **Proportion explained.** gemelli gives \eqn{s / \sum s}; `ctf()`
#'   gives \eqn{s^2 / \sum s^2}, the share of the variance, as [rpca()].
#' * **State loadings.** gemelli labels the state factors `PC1`, `PC2`, ...
#'   in increasing order of eigenvalue, the reverse of its trajectories'
#'   order; `ctf()` orders both by decreasing eigenvalue.
#' * **Repeated samples.** For samples of one subject at one state, gemelli
#'   means to average them, but replaces the first one's counts by their
#'   mean truncated to whole numbers, keeps the others in the counts it
#'   orders subjects and states by, and names the cell after the last one.
#'   `ctf()` averages their counts, as if the table had one sample with the
#'   mean counts, and gives each of them the cell's trajectory (so they are
#'   at distance 0).
#' * **Filtering.** gemelli fails (`ValueError`) when its filters remove a
#'   sample; `ctf()` leaves the sample out.
#' * A value is missing exactly when its count is 0 (a robust clr value of
#'   exactly 0 is missing in gemelli), and samples with a single non-zero
#'   feature are dropped with a warning, where gemelli keeps them as missing
#'   samples, as for [rpca()].
#' * gemelli sorts subjects and states with numpy's (unstable) quicksort;
#'   `ctf()` breaks ties in their total counts by their order in the
#'   results. With ties, gemelli's random starts can be given to the subjects
#'   in another order, which changes the results slightly.
#' * With `n_axes = 2`, gemelli adds a third axis of zeros to its outputs
#'   (for its plotting tool); `ctf()` does not.
#' * Biplot axes whose variance is at rounding-error level (when there are
#'   no more subjects or features than axes) are dropped with a warning, as
#'   by [rpca()].
#'
#' What gemelli does and `ctf()` keeps, because it defines the results:
#' the power method deflates each random start by the sum of the current
#' eigenvalues times the start's own outer product (not by the components
#' found so far), and measures each start's eigenvalue against all the
#' components, those not found yet still vectors of ones.
#'
#' @section Sequencing depth:
#' `ctf()` uses the robust clr of [rpca()], so the same caution applies: it
#' is not a correction for uneven sequencing depth, and depth can reach the
#' result through which values are missing. Schloss (2026) found that robust
#' Aitchison PCA "was not insensitive to uneven sequencing effort and did
#' not perform as well as rarefaction" (see also Schloss 2024). See
#' "Sequencing depth" in [rpca()] for a check.
#'
#' @references
#' `r mieco_refs('martino2021', 'anandkumar2014', 'matsumoto1998', 'martino2019a', 'schloss2026', 'schloss2024')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @seealso [rpca()], for a table without repeated measures;
#'   [first_differences()], [volatility()] and [nmit()], other methods for
#'   repeated measures; [principal_response_curves()], which follows
#'   treatment groups over time.
#'
#' @export
#' @examples
#'     # 8 subjects in two groups, sampled at 4 time points (one sample
#'     # missing); zeros in the counts.
#'     set.seed(1)
#'     meta <- data.frame(
#'       subject = rep(sprintf('p%d', 1:8), each = 4),
#'       day     = rep(c(0, 7, 14, 28), 8),
#'       group   = rep(c('a', 'b'), each = 16) )
#'     meta <- meta[-6, ]
#'     rownames(meta) <- sprintf('s%02d', seq_len(nrow(meta)))
#'     counts <- matrix(
#'       rpois(nrow(meta) * 20, 30) * rbinom(nrow(meta) * 20, 1, 0.7), nrow(meta), 20,
#'       dimnames = list(rownames(meta), paste0('f', 1:20)) )
#'     b <- meta$group == 'b'
#'     counts[b, 1:3] <- counts[b, 1:3] * (1 + meta$day[b] / 7)
#'
#'     ord <- ctf(counts, 'subject', 'day', meta, cpus = 1)
#'     ord
#'     attr(ord, 'state_loadings')
#'
#'     # The subjects, coloured by group: `data` may have a row per sample.
#'     plot(ord, groups = 'group', data = meta)
#'
#'     # Each subject's trajectory on the first component.
#'     plot(ord, type = 'curve', groups = 'group', data = meta)
#'
#'     # Distances between samples, from their trajectories. The groups are of
#'     # subjects, so whole subjects are permuted (p2, a sample short, stays
#'     # where it is, as a warning says).
#'     permanova(attr(ord, 'dm'), 'group', meta, plots = 'subject', permutations = 99, cpus = 1)
#'
ctf <- function (
    counts,
    subjects,
    states,
    data                  = NULL,
    margin                = 1L,
    n_axes                = 3L,
    max_iters             = 25L,
    max_power_iters       = 25L,
    n_starts              = 25L,
    tol                   = 1e-7,
    min_sample_count      = 0,
    min_feature_count     = 0,
    min_feature_frequency = 0,
    cpus                  = n_cpus() ) {
  mieco_begin('ctf')

  if (missing(subjects))
    stop_input('`subjects` is required: one value per sample, or a column name of `data`.', arg = 'subjects')
  if (missing(states))
    stop_input('`states` is required: one value per sample, or a column name of `data`.', arg = 'states')
  if (is.character(subjects) && is.character(states) && length(subjects) == 1L &&
      length(states) == 1L && identical(subjects, states))
    stop_input('`subjects` and `states` must be different columns.', arg = 'states')

  validate_counts()
  validate_margin()
  validate_cpus()
  if (!is.null(data)) data <- sample_data(data)
  na_rule(environment(), 'counts', c('subjects', 'states'))

  k         <- ord_arg(n_axes, '`n_axes` must be a whole number from 1 to 10.', whole = TRUE, lo = 1, hi = 10)
  max_iters <- ord_arg(max_iters, '`max_iters` must be a whole number from 1 to 1000000.', whole = TRUE, lo = 1, hi = 1e6)
  max_pit   <- ord_arg(max_power_iters, '`max_power_iters` must be a whole number from 1 to 1000000.', whole = TRUE, lo = 1, hi = 1e6)
  n_starts  <- ord_arg(n_starts, '`n_starts` must be a whole number from 1 to 1000000.', whole = TRUE, lo = 1, hi = 1e6)
  tol       <- ord_arg(tol, '`tol` must be a number of at least 0.')

  min_sample_count      <- ord_arg(min_sample_count,      '`min_sample_count` must be a number of at least 0.')
  min_feature_count     <- ord_arg(min_feature_count,     '`min_feature_count` must be a number of at least 0.')
  min_feature_frequency <- ord_arg(min_feature_frequency, '`min_feature_frequency` must be a number from 0 to 100.', hi = 100)


  #--------------------------------------------------------
  # Sample and feature names, and each sample's subject
  # and state.
  #--------------------------------------------------------
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n <- as.integer(dims[[1]])

  labels    <- if (length(dn[[1]])) as.character(dn[[1]])
  sam_names <- if (is.null(labels)) as.character(seq_len(n)) else labels
  fea_names <- if (is.null(dn[[2]])) as.character(seq_len(dims[[2]])) else as.character(dn[[2]])

  idx <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data frame of sample metadata.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE, optional = TRUE)
    rn   <- if (.row_names_info(data) > 0) rownames(data)
    idx  <- match_rows(labels, n, rn, nrow(data), ref = '`counts`')
  }
  subj <- ctf_var(subjects, 'subjects', data, idx, labels, n)
  st   <- ctf_var(states,   'states',   data, idx, labels, n)


  #--------------------------------------------------------
  # Filter (rpca()'s filters), keeping the counts.
  #--------------------------------------------------------
  tab <- .Call(
    C_rpca_joint_table, counts, margin, NULL, NULL,
    min_sample_count, min_feature_count, min_feature_frequency, 2L, cpus )

  if (length(tab$single))
    warning(
      call. = FALSE,
      length(tab$single), ' sample(s) with a single non-zero feature ',
      'removed (their robust clr is 0, which carries no information): ',
      rpca_list(sam_names[tab$single]) )

  kept <- tab$samples
  if (!length(kept))
    stop_input('No samples are left after filtering.', arg = 'counts')

  tensor <- ctf_tensor(tab, subj[kept], st[kept], sam_names[kept], fea_names[tab$features])
  dims   <- c(tensor$I, tensor$J, tensor$K)

  if (k > max(dims))
    stop_input(sprintf(
      '`n_axes` (%d) must be at most the largest of the numbers of subjects (%d), features (%d) and states (%d).',
      k, dims[[1]], dims[[2]], dims[[3]] ), arg = 'n_axes' )

  res <- .Call(
    C_ctf, tensor$ei, tensor$ej, tensor$ek, tensor$ev, dims, k,
    max_iters, max_pit, n_starts, tol, FALSE, cpus )

  ctf_finish(res, tensor, cpus)
}



# One per-sample variable (`subjects`, `states`) of the n samples: values,
# without NA (na_rule() has left out samples with NA).
ctf_var <- function (v, arg, data, idx, labels, n) {
  if (is.null(v))
    stop_input('`', arg, '` is required: one value per sample, or a column name of `data`.', arg = arg)
  val <- per_sample(v, arg, data, idx, labels, n, ref = '`counts`')
  if (!is.atomic(val) || length(val) != n)
    stop_input('`', arg, '` must have one value per sample.', arg = arg)
  if (is.factor(val)) val <- droplevels(val)
  val
}



#------------------------------------------------------------------------------
# The tensor of the kept samples (C_rpca_joint_table()'s `tab`, with counts):
# subjects, features and states in gemelli's orders, samples of one cell
# averaged, robust clr. Returns list(ei, ej, ek, ev (the observed entries,
# 0-based, sorted by subject, state, feature), I, J, K, and the orders:
# subjects, states (the distinct values, in the results' order), features
# (the kept features' names, in the table's order), ipos, jpos, kpos (each
# one's 0-based index in the tensor), samples (the kept samples' names),
# si, ti (each sample's subject and state, as indices into subjects and
# states), subj, st (their values)).
#------------------------------------------------------------------------------
ctf_tensor <- function (tab, subj, st, samples, features) {

  lev_s <- long_levels(subj)
  lev_t <- long_levels(st)
  if (length(lev_s) < 2L)
    stop_input(sprintf(
      'CTF needs at least two subjects (after filtering), but there is only one: %s.',
      name_list(lev_s) ), arg = 'subjects' )
  if (length(lev_t) < 2L)
    stop_input(sprintf(
      'CTF needs at least two states (after filtering), but there is only one: %s.',
      name_list(lev_t) ), arg = 'states' )

  si <- match(as.character(subj), lev_s)
  ti <- match(as.character(st), lev_t)
  I  <- length(lev_s)
  K  <- length(lev_t)
  J  <- length(features)
  n  <- length(samples)

  cell <- (si - 1) * K + ti
  dup  <- duplicated(cell) | duplicated(cell, fromLast = TRUE)
  if (any(dup)) {
    pairs <- unique(paste0(lev_s[si[dup]], ' at ', lev_t[ti[dup]]))
    warning(
      call. = FALSE, sum(dup), ' samples share a subject and state with another ',
      'sample; their counts are averaged (', rpca_list(pairs), ').' )
  }

  # The counts of each cell, those of its samples averaged: sorted by
  # subject and state (in the results' order) and feature (the table's).
  # Keys are exact in doubles.
  key  <- (rep.int(cell, diff(tab$rpos)) - 1) * J + tab$ridx
  ukey <- sort(unique(key))
  v    <- core_group_sums(tab$rval, match(key, ukey), length(ukey))
  ucel <- ukey %/% J
  cels <- sort(unique(cell)) - 1
  gc   <- match(ucel, cels)
  v    <- v / tabulate(match(cell - 1, cels))[gc]

  # Robust clr of each cell's (observed) values.
  lv <- log(v)
  ev <- lv - (core_group_sums(lv, gc, length(cels)) / tabulate(gc, length(cels)))[gc]
  if (max(abs(ev)) < sqrt(.Machine$double.eps))
    stop_input(
      'There is no variation to ordinate: every sample\'s non-zero counts are ',
      'equal, so their robust clr is 0.', arg = 'counts' )

  # gemelli's orders: features by decreasing total (ties by name), subjects
  # and states by increasing total (ties in the results' order).
  ei  <- as.integer(ucel %/% K) + 1L
  ek  <- as.integer(ucel %% K) + 1L
  ej  <- as.integer(ukey %% J) + 1L
  tot <- function (g, k) core_group_sums(v, g, k)
  pos <- function (o) { p <- integer(length(o)); p[o] <- seq_along(o) - 1L; p }
  ipos <- pos(order(tot(ei, I), seq_len(I)))
  jpos <- pos(order(-tot(ej, J), features, method = 'radix'))
  kpos <- pos(order(tot(ek, K), seq_len(K)))

  # The entries' indices in the tensor, sorted by subject, state, feature.
  ei <- ipos[ei]; ej <- jpos[ej]; ek <- kpos[ek]
  o  <- order(ei, ek, ej)
  ei <- ei[o]; ej <- ej[o]; ek <- ek[o]; ev <- ev[o]

  if (length(ev) == as.double(I) * J * K)
    stop_input(
      'CTF needs missing values, and this tensor has none: every subject has ',
      'a sample at every state, and no count is 0 (gemelli refuses such data, ',
      'as other methods suit it better, such as rpca() or pca() of the clr ',
      'values).', arg = 'counts' )

  list(
    ei = ei, ej = ej, ek = ek, ev = ev, I = I, J = J, K = K,
    subjects = lev_s, states = lev_t, features = features,
    ipos = ipos, jpos = jpos, kpos = kpos,
    samples = samples, si = si, ti = ti, subj = subj, st = st )
}



#------------------------------------------------------------------------------
# The ordination from C_ctf()'s list `res` and the tensor's orders.
#------------------------------------------------------------------------------
ctf_finish <- function (res, tensor, cpus) {

  te   <- tensor
  I    <- te$I
  R    <- length(res$lambda)
  comp <- paste0('PC', seq_len(R))

  # The factors, rows in the results' orders.
  A <- res$A[te$ipos + 1L, , drop = FALSE]
  B <- res$B[te$jpos + 1L, , drop = FALSE]
  C <- res$C[te$kpos + 1L, , drop = FALSE]
  dimnames(A) <- list(te$subjects, comp)
  dimnames(B) <- list(te$features, comp)
  dimnames(C) <- list(te$states,   comp)

  # Each state's value, as given (a number stays a number).
  st_vals <- te$st[match(te$states, as.character(te$st))]

  # Trajectories: a_i c_k for every sample, centred over the cells with
  # samples.
  cell <- (te$si - 1) * te$K + te$ti
  traj <- A[te$si, , drop = FALSE] * C[te$ti, , drop = FALSE]
  uc   <- !duplicated(cell)
  traj <- sweep(traj, 2L, core_col_means(traj[uc, , drop = FALSE]))
  dimnames(traj) <- list(NULL, comp)

  trajectories <- data.frame(
    sample = te$samples, subject = te$subj, state = te$st,
    stringsAsFactors = FALSE )
  trajectories <- cbind(trajectories, as.data.frame(traj))

  ft <- B[rep(seq_len(te$J), each = te$K), , drop = FALSE] *
        C[rep(seq_len(te$K), te$J), , drop = FALSE]
  ft <- sweep(ft, 2L, core_col_means(ft))
  dimnames(ft) <- list(NULL, comp)
  feature_trajectories <- cbind(
    data.frame(feature = rep(te$features, each = te$K), state = rep(st_vals, te$J),
               stringsAsFactors = FALSE),
    as.data.frame(ft) )

  dm <- structure(
    .Data  = .Call(C_ctf_dist, unname(traj), cpus),
    Size   = length(te$samples),
    Labels = te$samples,
    Diag   = FALSE,
    Upper  = FALSE,
    method = 'ctf',
    class  = c('mieco', 'dist'),
    .mieco = mieco_stamp('dist', title = 'CTF Trajectory Distance') )

  # The subject biplot.
  s2    <- res$eig
  total <- core_sum(s2)
  keep  <- rpca_keep_axes(s2, 0)
  s2    <- s2[keep]
  loadings <- res$loadings[te$jpos + 1L, keep, drop = FALSE]
  dimnames(loadings) <- list(te$features, paste0('PC', seq_len(sum(keep))))
  scores <- res$scores[te$ipos + 1L, keep, drop = FALSE]

  x <- ord_result(
    scores, 'ctf', te$subjects, prefix = 'PC',
    eig      = s2 / (I - 1L),
    prop     = s2 / total,
    trace    = total / (I - 1L),
    loadings = loadings,
    state_loadings       = C,
    trajectories         = trajectories,
    feature_trajectories = feature_trajectories,
    dm       = dm,
    factors  = list(lambda = res$lambda, subjects = A, features = B, states = C),
    cost     = res$cost,
    n_iters  = res$n_iters )

  # The trajectories are a plot too.
  m <- attr(x, '.mieco', exact = TRUE)
  m$plots <- c(m$plots, 'curve')
  attr(x, '.mieco') <- m
  x
}



# ctf()'s state loadings as a data frame: `state` (as given: a number
# stays a number) and one column per component.
ctf_state_frame <- function (x) {
  sl <- attr(x, 'state_loadings', exact = TRUE)
  df <- id_frame(sl, 'state')
  ft <- attr(x, 'feature_trajectories', exact = TRUE)
  st <- if (is.data.frame(ft)) unique(ft$state)
  if (length(st) == nrow(df)) df$state <- st
  df
}
