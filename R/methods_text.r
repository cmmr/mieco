# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' A Methods Paragraph for a Result
#'
#' Describes how a result was made, as text for the methods section of a
#' manuscript: one sentence per mieco function in the result's history
#' (see [mieco]), each with the method's name, the call with the arguments
#' that were given a value other than the default, and the method's
#' references, followed by those references in full.
#'
#' The text is a draft to edit, not a finished paragraph. It can only say
#' what the history holds:
#'
#' * Count tables, metadata, trees and other large arguments are not in
#'   the history, so the text does not say what they were.
#' * For a function of several tables ([rpca_joint()], [diablo()]), the text
#'   names them, in quotes, and says which table each step before it
#'   prepared.
#' * The sentence of [alpha_clme()] gives the levels in the order tested.
#' * What was done to the data outside mieco, or before a result passed
#'   through another package, is not in it either.
#' * Arguments left at their defaults are not shown, apart from the number
#'   of permutations and each method's key settings (such as the orders
#'   `q` of [hill_extrapolation()]), which are shown whether given or not.
#' * Methods that [list_methods()] lists are named and cited from their
#'   registry rows. Every other function that returns a result has a
#'   sentence of its own, citing the method's main references from its
#'   help page (that page may cite more).
#'
#' @param x  A mieco result (or a count table that mieco transformed).
#' @param format  `"text"` (the default) for plain text, or `"markdown"`,
#'        which marks code with backticks, sets journal names in italics
#'        and writes DOIs as links.
#'
#' @return A character vector of class `mieco` (kind `methods_text`). Its
#'   first value, named `text`, is the paragraph. The others are the
#'   references it cites, in full, sorted and named by their keys in
#'   [list_references()]. `print()` wraps it to the width of the console;
#'   `writeLines()` writes one value per line.
#'
#' @seealso [mieco] for the history, [list_references()].
#' @export
#' @examples
#'     counts <- rarefy(ex_counts, seed = 1)
#'     dm     <- bray(counts)
#'     meta   <- data.frame(
#'       row.names = rownames(ex_counts),
#'       depth     = rowSums(ex_counts) )
#'
#'     methods_text(pcoa(dm))
#'
#'     test <- permanova(dm ~ depth, meta, permutations = 199, seed = 1)
#'     txt  <- methods_text(test, format = 'markdown')
#'     txt[['text']]
#'     names(txt)
#'
methods_text <- function (x, format = c('text', 'markdown')) {
  native_fn('methods_text')
}


# The paragraph, wrapped, then the references with a hanging indent.
print_mieco_methods_text <- function (x, width = NULL, ...) {
  if (is.null(width)) width <- getOption('width', 80L)
  txt  <- unclass(mieco_plain(x))
  refs <- txt[-1L]
  writeLines(strwrap(txt[[1L]], width = width))
  if (length(refs)) {
    writeLines(c('', 'References', ''))
    for (r in refs) writeLines(strwrap(r, width = width, exdent = 4L))
  }
  invisible(x)
}
