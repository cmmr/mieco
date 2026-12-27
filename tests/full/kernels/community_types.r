# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/community_types.r, for the tests alone: README.md, here.

# The feature of largest mean proportion in each type: its name, or its
# position when the features are unnamed. NA without profiles.
types_top_feature <- function (profiles, k) {
  if (is.null(profiles)) return (rep(NA_character_, k))
  nms <- colnames(profiles)
  if (is.null(nms)) nms <- as.character(seq_len(ncol(profiles)))
  nms[apply(profiles, 1L, which.max)]
}

# `n_types` as given: whole numbers, in order, each once.
types_numbers <- function (x) {
  if (!is.numeric(x) || length(x) == 0 || any(!is.finite(x)) || any(x != floor(x)))
    stop_input('`n_types` must be whole numbers.', arg = 'n_types')
  sort(unique(as.integer(pmax(pmin(x, .Machine$integer.max), 0))))
}
