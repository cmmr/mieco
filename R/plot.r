# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Words, colours and checks of arguments for the functions that draw from a table
# (plot_composition(), plot_ternary(), ...). The core lays every plot out (R/plot_core.r).


# A number for a title or label: `digits` significant digits, as
# print_mieco_test() shows them.
plot_num <- function (v, digits = 3L) {
  if (length(v) == 0 || is.na(v[[1]])) return ('NA')
  trimws(formatC(v[[1]], digits = digits, format = 'g'))
}


# A p-value for a title or label, as print_mieco_test() shows it.
plot_p <- function (p, digits = 3L) {
  if (length(p) == 0 || is.na(p[[1]])) return ('NA')
  trimws(format.pval(p[[1]], digits = digits))
}


# Whether `s` is text to draw: a non-empty string.
plot_has_text <- function (s) {
  is.character(s) && length(s) >= 1 && !all(is.na(s)) && any(nzchar(s[!is.na(s)]))
}


# `s` with its first letter in upper case: for a caption made of notes.
plot_capitalise <- function (s) {
  if (!plot_has_text(s)) return (s)
  paste0(toupper(substr(s, 1, 1)), substring(s, 2))
}


# "1 Sample" or "49 Samples": `n` and `word`, made plural unless n is 1.
plot_count_of <- function (n, word) {
  paste0(n, ' ', word, if (n != 1) 's')
}


# " by site" when `groups` names a column of `data`, else "": for titles
# such as "Composition of 49 Samples by site".
plot_by <- function (groups, data) {
  if (is.character(groups) && length(groups) == 1 && !is.na(groups) &&
      !is.null(data) && groups %in% colnames(data))
    paste(' by', groups)
  else ''
}


# "Spearman" from "spearman".
plot_cap <- function (s) {
  paste0(toupper(substring(s, 1L, 1L)), substring(s, 2L))
}


# The colors of `k` groups, safe for color vision deficiencies: the
# Okabe-Ito palette (Okabe & Ito 2008, as grDevices::palette.colors() of
# R >= 4.0 has it), yellow and black last, for up to 8 groups. No palette
# of more colors is distinguishable to everyone: for 9 or more,
# hcl.colors()'s "Dark 3", even hues at one lightness (R >= 3.6.0).
PLOT_OKABE_ITO <- c('#E69F00', '#56B4E9', '#009E73', '#0072B2', '#D55E00', '#CC79A7', '#F0E442', '#000000')
plot_palette <- function (k) {
  if (k <= length(PLOT_OKABE_ITO)) return (PLOT_OKABE_ITO[seq_len(k)])
  grDevices::hcl.colors(k, 'Dark 3')
}


# Colour of the marks that don't stand out.
PLOT_MUTED <- 'grey50'


# Checks `legend` (plot_legend_side()): where the legend goes, outside the
# plot region. (Was a position inside it; see plot_legend_side().)
plot_legend_pos <- function (legend) plot_legend_side(legend)


# Checks a count of things to draw or label (`loadings`, `labels`, `n_taxa`,
# ...): a number >= 0, Inf, TRUE (all) or FALSE (none). Returns a number.
plot_count <- function (v, arg) {
  if (isTRUE(v))  return (Inf)
  if (isFALSE(v)) return (0)
  if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 0)
    stop_input('`', arg, '` must be a number of at least 0, Inf, TRUE or FALSE.', arg = arg)
  floor(v)
}


# Checks `legend`: where a plot draws its legend, outside the plot region,
# as every mieco plot does: "right", "bottom", or NULL, FALSE or NA for
# none. Returns the side, or NULL. The keywords of graphics::legend() that
# placed a legend inside the plot before are still taken, for code written
# then: those of the bottom ("bottom", "bottomleft", "bottomright") put it
# below, the others on the right.
PLOT_LEGEND_INSIDE <- c('bottomright', 'bottomleft', 'left', 'topleft', 'top', 'topright', 'center')
plot_legend_side <- function (legend) {
  if (is.null(legend) || isFALSE(legend) || identical(legend, NA)) return (NULL)
  if (!is.character(legend) || length(legend) != 1 || !legend %in% c('right', 'bottom', PLOT_LEGEND_INSIDE))
    stop_input('`legend` must be "right", "bottom", or NULL for none.', arg = 'legend')
  if (legend %in% c('right', 'bottom')) return (legend)
  if (startsWith(legend, 'bottom')) 'bottom' else 'right'
}
