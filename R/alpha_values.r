# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Alpha Diversity Values
#'
#' [alpha_div()] and the metric functions ([shannon()], [observed()],
#' [faith()], ...) return one value per sample: a numeric vector, named by
#' sample, of class `mieco_alpha`. The class only carries the metric's name,
#' so that the tests and plots made from the values can name it: a test of
#' `adiv <- shannon(counts)` is titled "Kruskal-Wallis Test of Shannon
#' Diversity Index", and its `metric` column is `"shannon"`, whatever the
#' variable holding the values is called.
#'
#' The values print as a plain named vector, and work wherever a numeric
#' vector does. They keep the metric's name only while they are the
#' metric's values: arithmetic (`adiv * 2`, `log(adiv)`), subsetting
#' (`adiv[1:5]`), [c()] and [as.numeric()] give a plain vector. To test a
#' subset and keep the name, subset the counts, or the samples through the
#' test's `data`. A data frame or matrix of values names its metrics by its
#' column names, as `sapply(c("shannon", "observed"), alpha_div, counts =
#' counts)` does.
#'
#' **Attributes:** `method`, the metric's ID (as in [list_metrics()]), and
#' `display`, a list holding `title`, the metric's name (with its order
#' `q` for [hill()], [renyi()], [tsallis()] and [hill_phylo()]); see
#' [mieco_display].
#'
#' @name mieco_alpha
#' @examples
#'     adiv <- shannon(ex_counts)
#'     adiv
#'     attr(adiv, 'method')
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
  v <- set_display(v, title = title)
  class(v) <- 'mieco_alpha'
  v
}


# `x` as a plain double vector, with its names.
alpha_plain <- function (x) {
  nms <- names(x)
  x   <- as.vector(unclass(x), 'double')
  names(x) <- nms
  x
}


#' @export
print.mieco_alpha <- function (x, ...) {
  print(alpha_plain(x), ...)
  invisible(x)
}

#' @export
format.mieco_alpha <- function (x, ...) {
  format(alpha_plain(x), ...)
}

#' @export
Ops.mieco_alpha <- function (e1, e2) {
  if (inherits(e1, 'mieco_alpha')) e1 <- alpha_plain(e1)
  if (missing(e2)) return (get(.Generic)(e1))
  if (inherits(e2, 'mieco_alpha')) e2 <- alpha_plain(e2)
  get(.Generic)(e1, e2)
}

#' @export
Math.mieco_alpha <- function (x, ...) {
  get(.Generic)(alpha_plain(x), ...)
}

#' @export
as.data.frame.mieco_alpha <- function (x, ...) {
  as.data.frame.vector(alpha_plain(x), ...)
}
