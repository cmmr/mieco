# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Alpha Diversity Values
#'
#' [alpha_div()] and the metric functions ([shannon()], [observed()],
#' [faith()], ...) return one value per sample: a numeric vector, named by
#' sample, that is a mieco result (see [mieco]) of kind `alpha` (see
#' [mieco_kinds]). Being a result only carries the metric's name, so that
#' the tests and plots made from the values can name it: a test of
#' `adiv <- shannon(counts)` is titled "Kruskal-Wallis Test of Shannon
#' Diversity Index", and its `metric` column is `"shannon"`, whatever the
#' variable holding the values is called.
#'
#' The values print as a plain named vector, and work wherever a numeric
#' vector does. They keep the metric's name only while they are the
#' metric's values: arithmetic (`adiv * 2`, `log(adiv)`), comparisons
#' (`adiv > 2`), subsetting (`adiv[1:5]`), [c()] and [as.numeric()] give a
#' plain vector. To test a subset and keep the name, subset the counts, or
#' the samples through the test's `data`. A data frame or matrix of values
#' names its metrics by its column names, as `sapply(c("shannon",
#' "observed"), alpha_div, counts = counts)` does.
#'
#' **Attributes:** `method`, the metric's ID (as in [list_metrics()]), and
#' `.mieco` (see [mieco]), whose `title` is the metric's name (with its
#' order `q` for [hill()], [renyi()], [tsallis()] and [hill_phylo()]).
#' The values have no plot of their own: test them with [alpha_test()],
#' whose results do (see [alpha_test_plots]).
#'
#' @name mieco_alpha
#' @examples
#'     adiv <- shannon(ex_counts)
#'     adiv
#'     attr(adiv, 'method')
#'     attr(adiv, '.mieco')$title
#'     is_mieco(adiv, 'alpha')
#'
#'     # Arithmetic gives a plain vector.
#'     exp(adiv)
NULL


# One value per sample from metric `id`, with its name; `q` (or another
# order, as "theta = 0") adds the order to the title.
alpha_values_result <- function (v, id, order = NULL) {
  title <- METRICS$name[match(id, METRICS$id)]
  if (!is.null(order)) title <- paste0(title, ' (', order, ')')
  attr(v, 'method') <- id
  new_mieco(v, 'alpha', title = title)
}


# `x` as a plain double vector, with its names.
alpha_plain <- function (x) {
  nms <- names(x)
  x   <- as.vector(unclass(x), 'double')
  names(x) <- nms
  x
}


print_mieco_alpha <- function (x, ...) {
  print(alpha_plain(x), ...)
  invisible(x)
}

format_mieco_alpha <- function (x, ...) {
  format(alpha_plain(x), ...)
}

# Arithmetic gives a plain vector.
after_math_mieco_alpha <- function (res) math_plain(res)

as_data_frame_mieco_alpha <- function (x, ...) {
  as.data.frame.vector(alpha_plain(x), ...)
}
