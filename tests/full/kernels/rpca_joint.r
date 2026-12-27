# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Ported from gemelli 0.0.13 (gemelli/rpca.py: joint_rpca(),
# rpca_with_cv()), which carries this notice:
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
# From R/rpca_joint.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# The tables: read, filtered, and cut to the samples in all of them.
#
# Returns list(csr, samples, features, table): csr, one list(rpos, ridx,
# rval, m) per table over the samples used (CSR, 0-based columns, robust
# clr or given values at the observed entries); the samples' names; the
# features' names, all tables'; a factor naming each feature's table; and
# all_samples (every table's), first and n0_first (the first table's sample
# names and number, before filtering).
#------------------------------------------------------------------------------
rpca_joint_tables <- function (counts, margin, norm, msc, mfc, mff, shared_names, cpus) {

  if (!is.list(counts) || is.data.frame(counts) || isS4(counts) ||
      inherits(counts, c('simple_triplet_matrix', 'rbiom')) || length(counts) < 1L)
    stop_input('`counts` must be a list of count tables of the same samples.', arg = 'counts')

  Q  <- length(counts)
  tn <- names(counts)
  if (is.null(tn)) tn <- paste0('table', seq_len(Q))
  if (anyNA(tn) || any(!nzchar(tn)))
    stop_input('Every table in `counts` must be named (or none).', arg = 'counts')
  if (anyDuplicated(tn))
    stop_input(sprintf('Table names must be unique; %s is repeated.',
                       name_list(unique(tn[duplicated(tn)]))), arg = 'counts')

  # Each table, as the other count methods read it.
  tabs <- lapply(seq_len(Q), function (q) tryCatch(
    rpca_joint_read(counts[[q]], margin, norm, tn[[q]]),
    error = function (e) restate_error(e, sprintf('Table "%s": %s', tn[[q]], conditionMessage(e)), arg = 'counts') ))

  # Samples are matched by name, or else by position.
  named <- vapply(tabs, function (b) !is.null(b$samples), logical(1))
  if (any(named) && !all(named))
    stop_input(
      'Some tables in `counts` have sample names and some don\'t; ',
      'give every table sample names, to match them.', arg = 'counts' )
  if (!all(named)) {
    ns <- vapply(tabs, `[[`, integer(1), 'n0')
    if (length(unique(ns)) > 1L)
      stop_input(sprintf(
        'The tables have different numbers of samples (%s); without sample names, they must have the same samples in the same order.',
        paste(ns, collapse = ', ') ), arg = 'counts' )
    for (q in seq_len(Q)) tabs[[q]]$samples <- as.character(seq_len(ns[[q]]))
  }
  for (q in seq_len(Q))
    if (anyDuplicated(tabs[[q]]$samples))
      stop_input(sprintf('Table "%s" has repeated sample names: %s.', tn[[q]],
        name_list(unique(tabs[[q]]$samples[duplicated(tabs[[q]]$samples)]))), arg = 'counts')

  # Feature names, unique over all the tables: those that several have take
  # their table's name with `shared_names = "suffix"`.
  own <- lapply(tabs, function (b) unique(b$features))
  dup <- unlist(own, use.names = FALSE)
  dup <- unique(dup[duplicated(dup)])
  if (length(dup) && shared_names == 'suffix')
    for (q in seq_len(Q)) {
      i <- tabs[[q]]$features %in% dup
      tabs[[q]]$features[i] <- paste0(tabs[[q]]$features[i], ':', tn[[q]])
    }
  fea <- unlist(lapply(tabs, `[[`, 'features'), use.names = FALSE)
  if (anyDuplicated(fea)) {
    bad <- unique(fea[duplicated(fea)])
    stop_input(
      'Feature names must be unique across the tables in `counts`; ', name_list(bad),
      if (length(bad) == 1L) ' is' else ' are', ' repeated',
      if (all(bad %in% dup)) ': with `shared_names` "suffix", each takes its table\'s name', '.', arg = 'counts' )
  }

  # Every sample's name, and the first table's samples.
  ids <- list(
    all_samples = unique(unlist(lapply(tabs, `[[`, 'samples'), use.names = FALSE)),
    first = tabs[[1]]$samples, n0_first = tabs[[1]]$n0 )

  # The samples in every table, in the first's order.
  shared <- function (sets) {
    s <- sets[[1]]
    for (q in seq_along(sets)[-1]) s <- s[s %in% sets[[q]]]
    s
  }
  dropped <- function (sets, s) {
    out <- setdiff(unique(unlist(sets, use.names = FALSE)), s)
    if (length(out))
      warning(
        call. = FALSE, length(out), ' sample(s) not in every table removed',
        if (norm == 'rclr') ' (after filtering)', ': ', rpca_list(out) )
  }

  if (norm == 'none') {
    s <- shared(lapply(tabs, `[[`, 'samples'))
    if (!length(s)) stop_input('No sample is in every table of `counts`.', arg = 'counts')
    dropped(lapply(tabs, `[[`, 'samples'), s)
    csr <- lapply(tabs, function (b) {
      x   <- t(b$x[match(s, b$samples), , drop = FALSE])  # features x samples
      obs <- !is.na(x)
      cnt <- colSums(obs)
      list(
        rpos = c(0L, as.integer(cumsum(cnt))),
        ridx = as.integer((which(obs) - 1L) %% nrow(x)),
        rval = as.double(x[obs]),
        m    = nrow(x) )
    })
    return (c(ids, list(
      csr = csr, samples = s, features = fea,
      table = factor(rep(tn, lengths(lapply(tabs, `[[`, 'features'))), levels = tn) )))
  }

  # Robust clr: filter each table, keep the samples in all, and filter
  # those tables again (as gemelli, the features dropped the first time
  # stay dropped).
  single <- vector('list', Q)
  pass1  <- lapply(seq_len(Q), function (q) tryCatch(
    .Call(C_rpca_joint_table, tabs[[q]]$x, tabs[[q]]$margin, NULL, NULL, msc, mfc, mff, FALSE, cpus),
    error = function (e) restate_error(e, sprintf('Table "%s": %s', tn[[q]], conditionMessage(e)), arg = 'counts') ))
  kept1 <- lapply(seq_len(Q), function (q) tabs[[q]]$samples[pass1[[q]]$samples])
  for (q in seq_len(Q)) single[[q]] <- pass1[[q]]$single
  s1 <- shared(kept1)
  if (!length(s1))
    stop_input('No sample is in every table of `counts` after filtering.', arg = 'counts')
  dropped(kept1, s1)

  pass2 <- lapply(seq_len(Q), function (q) {
    b <- tabs[[q]]
    cols <- seq_along(b$features) %in% pass1[[q]]$features
    .Call(C_rpca_joint_table, b$x, b$margin, match(s1, b$samples), cols, msc, mfc, mff, TRUE, cpus) })
  kept2 <- lapply(seq_len(Q), function (q) tabs[[q]]$samples[pass2[[q]]$samples])
  for (q in seq_len(Q)) single[[q]] <- union(single[[q]], pass2[[q]]$single)
  s2 <- shared(kept2)

  for (q in seq_len(Q))
    if (length(single[[q]]))
      warning(
        call. = FALSE, 'Table "', tn[[q]], '": ',
        length(single[[q]]), ' sample(s) with a single non-zero feature ',
        'removed (their robust clr is 0, which carries no information): ',
        rpca_list(tabs[[q]]$samples[single[[q]]]) )

  if (!length(s2))
    stop_input('No sample is in every table of `counts` after filtering.', arg = 'counts')

  csr <- lapply(seq_len(Q), function (q) {
    p <- pass2[[q]]
    rows <- match(s2, kept2[[q]])
    len  <- diff(p$rpos)[rows]
    e    <- rep.int(p$rpos[rows], len) + sequence(len)   # sequence(from = ) needs R 4.0
    list(rpos = c(0L, as.integer(cumsum(len))), ridx = p$ridx[e], rval = p$rval[e],
         m = length(p$features)) })
  fea_kept <- lapply(seq_len(Q), function (q) tabs[[q]]$features[pass2[[q]]$features])

  c(ids, list(
    csr = csr, samples = s2, features = unlist(fea_kept, use.names = FALSE),
    table = factor(rep(tn, lengths(fea_kept)), levels = tn) ))
}

# One table: list(x, margin, samples, features, n0), with x a table the C
# code reads (rclr) or a dense numeric samples x features matrix (none).
rpca_joint_read <- function (counts, margin, norm, name) {

  if (is.data.frame(counts)) counts <- as.matrix(counts)
  validate_counts()
  validate_margin()

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  sam <- if (!is.null(dn[[1]])) as.character(dn[[1]])
  fea <- if (is.null(dn[[2]])) paste0(name, ':', seq_len(dims[[2]])) else as.character(dn[[2]])

  if (norm == 'none') {
    x <- as.matrix(counts)
    if (margin == 2L) x <- t(x)
    if (!is.numeric(x))
      stop_input('`counts` must be numeric.', arg = 'counts')
    storage.mode(x) <- 'double'
    if (any(is.infinite(x)))
      stop_input('`counts` must not contain infinite values (NA marks a missing value).', arg = 'counts')
    margin <- 1L
    counts <- x
  }

  list(x = counts, margin = margin, samples = sam, features = fea, n0 = as.integer(dims[[1]]))
}
