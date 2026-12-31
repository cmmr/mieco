# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/palettes.r, for the tests alone: README.md, here.

# The gradients from grDevices::hcl.colors(): drawn at any number of steps
# as it draws them, so that the defaults are the colours they were.
GRADIENT_HCL <- list(
  ylorrd = list('YlOrRd', TRUE), ylgnbu = list('YlGnBu', TRUE), blues = list('Blues 3', TRUE),
  viridis = list('Viridis', FALSE), bluered = list('Blue-Red 3', FALSE) )


# mieco's default gradients: for values on both sides of a centre
# (correlations, log fold changes, CLR values), and for others.
GRADIENT_DEFAULT <- c(diverging = 'bluered', sequential = 'ylorrd')


# The colours of a continuous scale, `n` of them (NULL: the ramp as it
# is): from `colors`, a gradient's name (is_gradient()) or a vector of
# colours (a ramp, interpolated); NULL for the default of `kind`
# ("diverging" or "sequential", GRADIENT_DEFAULT), or `default`, a ramp
# of the plot's own.
gradient_colors <- function (colors, n = NULL, kind = 'sequential', default = NULL, arg = 'col') {
  ramp <- if (is.null(colors)) {
    if (!is.null(default)) default else gradient_ramp(GRADIENT_DEFAULT[[kind]])
  }
  else if (is_gradient(colors)) gradient_ramp(colors)
  else {
    ok <- (is.character(colors) || is.numeric(colors)) && length(colors) >= 1L && !anyNA(colors) &&
      all(vapply(colors, function (v) !inherits(tryCatch(grDevices::col2rgb(v), error = function (e) e), 'error'), TRUE))
    if (!ok)
      stop_input(
        '`', arg, '` must be the name of a gradient (list_gradients(): ',
        paste0('"', utils::head(GRADIENTS$id, 6), '"', collapse = ', '), ', ...), ',
        'with "-" before it to reverse it, or colours.', arg = arg )
    colors
  }
  if (is.null(n)) return (ramp)
  name <- if (is.null(colors) && is.null(default)) GRADIENT_DEFAULT[[kind]] else if (is_gradient(colors)) colors
  if (!is.null(name)) {
    h <- GRADIENT_HCL[[tolower(sub('^-', '', name))]]
    if (!is.null(h)) return (grDevices::hcl.colors(n, h[[1L]], rev = xor(h[[2L]], startsWith(name, '-'))))
  }
  if (length(ramp) == 1L) ramp <- c(ramp, ramp)
  grDevices::colorRampPalette(ramp)(n)
}


# A gradient's ramp of colours, reversed for a name that starts with "-".
gradient_ramp <- function (name) {
  rev_ <- startsWith(name, '-')
  id   <- tolower(sub('^-', '', name))
  v    <- strsplit(GRADIENTS$colors[match(id, GRADIENTS$id)], ',', fixed = TRUE)[[1L]]
  if (rev_) rev(v) else v
}
