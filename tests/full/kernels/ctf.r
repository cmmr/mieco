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
#
# From R/ctf.r, for the tests alone: README.md, here.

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
