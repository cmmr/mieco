# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/utils.r and R/metrics.r, for the tests alone: README.md, here. With these the
# tests of the registries (METRICS, DA_TESTS, ...) see that no name of a method is taken
# twice. (The matching itself is the core's: mi_match_name(), src/core/metrics.c.)

# For flexible matching: the IDs in a registry like METRICS, named by each
# row's name, id, and alt_ids, lowercased with non-letters removed. Names
# that only prefix one already present are left out.
make_haystack <- function (df) {
  result        <- character(0)
  names(result) <- character(0)
  alt_ids <- strsplit(df$alt_ids, ' ', fixed = TRUE)
  for (i in seq_len(nrow(df))) {
    ids <- c(df$name[[i]], df$id[[i]], stats::na.omit(alt_ids[[i]]))
    ids <- unique(gsub('[^a-z]', '', tolower(ids)))
    ids <- ids[order(nchar(ids), decreasing = TRUE)]
    res <- rep_len(df$id[[i]], length(ids))
    names(res) <- ids
    for (j in seq_along(res))
      if (!any(startsWith(names(result), names(res)[j])))
        result <- c(result, res[j])
  }
  return (result)
}


# Every name, ID and alias of a registry's entries, as letters only in lower
# case, each named after itself and holding its entry's ID. Unlike the
# haystack, it keeps an alias that begins another entry's longer name (such
# as 'ca', which begins 'capscale'), so that it can still be matched exactly.
exact_names <- function (registry) {
  key <- paste0('exact_', registry)
  if (is.null(CACHE[[key]])) {
    df  <- get(registry, envir = ENV, inherits = FALSE)
    alt <- strsplit(df$alt_ids, ' ', fixed = TRUE)
    res <- character(0)
    for (i in seq_len(nrow(df))) {
      nms <- unique(gsub('[^a-z]', '', tolower(c(df$name[[i]], df$id[[i]], stats::na.omit(alt[[i]])))))
      res <- c(res, stats::setNames(rep(df$id[[i]], length(nms)), nms))
    }
    CACHE[[key]] <- res
  }
  CACHE[[key]]
}
