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


# "Spearman" from "spearman".
plot_cap <- function (s) {
  paste0(toupper(substring(s, 1L, 1L)), substring(s, 2L))
}
