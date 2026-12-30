# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/da_test.r, for the tests alone: README.md, here.

# What a DA method's own `norm` did to the counts, for the result's
# `.mieco$norm` (?mieco): its `norm` attribute, or NULL for 'none'.
da_norm_record <- function (out) {
  norm <- attr(out, 'norm', exact = TRUE)
  if (is.character(norm) && length(norm) == 1L && !is.na(norm) && norm != 'none') norm
}

# A DA method's settings for da_sensitivity(): the rows of DA_SETTINGS, as
# a list by setting of list(type, default, values).
da_settings <- function (id) {
  rows <- DA_SETTINGS[DA_SETTINGS$id == id, , drop = FALSE]
  out  <- lapply(seq_len(nrow(rows)), function (i)
    list(type = rows$type[[i]], default = rows$default[[i]], values = rows$values[[i]]) )
  stats::setNames(out, rows$setting)
}
