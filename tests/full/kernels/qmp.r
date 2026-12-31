# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# qmp_rarefy() ports the steps of rarefy_even_sampling_depth() in QMP.R
# (https://github.com/raeslab/QMP), which is:
#
#   BSD 3-Clause License
#
#   Copyright (c) 2017, Raes Lab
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
# Modified port: the script's steps (sampling depths, the minimum, each
# sample's target, rarefying, scaling by the rarefied total and the load) are
# kept; ceiling() is not applied (counts must be integers), targets are
# floored with a tolerance for rounding, mieco's rarefy() C code replaces
# phyloseq::rarefy_even_depth(), and any table class is accepted. See
# plans/qmp.md.
#
# From R/qmp.r, for the tests alone: README.md, here.

# `load` (and `data`) by per_sample()'s rule, as `groups` in the tests: one
# finite value > 0 per sample, as doubles in the samples' order.
qmp_load <- function (load, data, labels, n) {

  if (is.null(load))
    stop_input('`load` is required: one value per sample, or a column name of `data`.', arg = 'load')

  idx <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(labels, n, dn, nrow(data), ref = '`counts`')
  }

  src <- if (!is.null(data) && is.character(load) && length(load) == 1 &&
             load %in% names(data)) load
  val <- per_sample(load, 'load', data, idx, labels, n, ref = '`counts`')
  what <- if (is.null(src)) '`load`' else paste0('`data` column ', name_list(src))

  if (!is.numeric(val) || is.factor(val))
    stop_input(what, ' must be numeric: each sample\'s total microbial load.', arg = 'load')

  # An exception to ?mieco_missing: the result has every sample of `counts`.
  if (anyNA(val)) {
    bad <- which(is.na(val))
    bad <- if (is.null(labels)) bad else labels[bad]
    stop_input(
      what, ' has missing values (NA) for ', length(bad), ' sample',
      if (length(bad) > 1) 's', ': ', name_list(bad), '. Absolute abundances ',
      'are returned for every sample of `counts`, so none is left out: give ',
      'each sample its load, or remove those samples first.',
      arg = if (is.null(src)) 'load' else 'data', samples = bad, columns = if (is.null(src)) 'load' else src,
      class = 'mieco_na_error' )
  }

  bad <- which(!is.finite(val) | val <= 0)
  if (length(bad))
    stop_input(
      sprintf(
        '%s must be finite and greater than 0, but is not for %d sample%s: %s',
        what, length(bad), if (length(bad) == 1) '' else 's',
        name_list(if (is.null(labels)) bad else labels[bad]) ), arg = 'load' )

  stats::setNames(as.double(val), labels)
}


# Each sample's total, for a validated count table.
sample_totals <- function (counts, margin) {
  as.vector(switch(
    get_matrix_package(counts),
    base   = if (margin == 1L) rowSums(counts) else colSums(counts),
    slam   = if (margin == 1L) slam::row_sums(counts) else slam::col_sums(counts),
    Matrix = if (margin == 1L) Matrix::rowSums(counts) else Matrix::colSums(counts) ))
}
