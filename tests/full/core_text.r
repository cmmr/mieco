# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The core's readers and writers of files (src/core/text_table.h, json.h,
# result_file.h), which the program in C uses, against those of R's program
# (R/cli_files.r, R/cli_json.r). For test-core_text.r of both tiers.

core_text <- function (fn, ...) .Call(C_mieco_call, fn, list(...), cpu_limits())

# What a call gives, or its error's class, `arg` and message: with the words
# that name the file taken out, which each side has of its own.
text_outcome <- function (expr) {
  tryCatch(expr, error = function (e) {
    msg <- gsub('`text`: the (file|table) "text"|`x`: the (file|table) "[^"]*"|^`text`|^The text', 'IT', conditionMessage(e))
    list(class = intersect(class(e), c('mieco_input_error', 'mieco_error')), message = gsub('text::|[^ "]*t[.]tsv::', 'IT::', msg))
  })
}

text_file <- file.path(tempdir(), 't.tsv')
text_put  <- function (text) {
  con <- file(text_file, 'wb')
  on.exit(close(con))
  writeBin(if (is.raw(text)) text else charToRaw(enc2utf8(text)), con)
}

# A file by R's reader, without what only R's program puts on it.
text_by_r <- function (text, wants, ...) {
  text_put(text)
  text_outcome(suppressWarnings(cli_read(list(file = text_file, samples = 'rows', ...), wants, 'x')))
}
r_matrix <- function (text) {
  text_by_r(text, 'matrix')
}

same_text <- function (core, r, info) {
  if (identical(core, r)) return (expect_true(TRUE))
  expect_identical(core, r, info = paste(c(encodeString(info), utils::capture.output(utils::str(core)), utils::capture.output(utils::str(r))), collapse = '\n'))
}
same_matrix <- function (text) same_text(text_outcome(core_text('.read_table', text = text)), r_matrix(text), text)
# Metadata, with the types that `...` gives; and one value per row.
same_data   <- function (text, ...) same_text(
  text_outcome(core_text('.read_table', text = text, as = 'data', arg = 'x', label = '`x`', file = text_file, ...)), text_by_r(text, 'metadata', ...), text )
same_values <- function (text, part = NULL) same_text(
  text_outcome(core_text('.read_table', text = text, as = 'values', part = part, arg = 'x', label = '`x`', file = text_file)), text_by_r(text, 'values', part = part), text )
same_dist   <- function (text, part = NULL) same_text(
  text_outcome(core_text('.read_table', text = text, as = 'dist', part = part)), text_by_r(text, 'dist', part = part), text )
same_tree   <- function (text, underscores = FALSE) same_text(
  text_outcome(core_text('.read_tree', text = text, underscores = underscores)),
  text_outcome(tryCatch(read_tree(text, underscores = underscores), error = function (e)
    stop_input('`text`: the file "text" can\'t be read as a tree: ', conditionMessage(e)))), text )

# The parts of a moxi file that mieco takes, against those of read_moxi()'s
# object.
same_moxi <- function (file, matrix) {
  r <- text_outcome(suppressWarnings({
    x <- read_moxi(file, matrix = matrix)
    list(matrix = matrix, margin = moxi_part(x, 'margin'), counts = moxi_part(x, 'counts'), data = moxi_part(x, 'data'),
         taxonomy = moxi_part(x, 'taxonomy'), tree = moxi_part(x, 'tree'))
  }))
  core <- text_outcome(suppressWarnings(core_text('.read_moxi', file = file, matrix = matrix)))
  if (!is.null(core$counts)) { expect_identical(attr(core$counts, '.margin'), core$margin); attr(core$counts, '.margin') <- NULL }
  for (k in names(r)) same_text(core[[k]], r[[k]], paste(basename(file), matrix, k))
}

same_biom <- function (text) {
  text_put(text)
  r <- text_outcome({
    x <- read_biom(text_file)
    list(matrix = 'counts', margin = moxi_part(x, 'margin'), counts = moxi_part(x, 'counts'), data = moxi_part(x, 'data'), taxonomy = moxi_part(x, 'taxonomy'), tree = NULL)
  })
  core <- text_outcome(core_text('.read_biom', text = text, arg = 'file', label = '`file`', file = text_file))
  if (!is.null(core$counts)) attr(core$counts, '.margin') <- NULL
  same_text(core, r, text)
}

r_json    <- function (text, indent) json_text(json_parse(text), indent)
same_json <- function (text) for (indent in c(FALSE, TRUE)) {
  core <- text_outcome(core_text('.read_json', text = text, indent = indent))
  r    <- text_outcome(r_json(text, indent))
  # (Both say that it is no JSON; where, in words of their own.)
  if (is.list(core) && is.list(r)) { core$message <- substr(core$message, 1, 20); r$message <- substr(r$message, 1, 20) }
  same_text(core, r, text)
}

r_node    <- function (x) { out <- character(0); node_write(x, function (...) out <<- c(out, paste0(..., collapse = ''))); paste(out, collapse = '') }
same_node <- function (x, info) {
  txt <- r_node(x)
  same_text(core_text('.write_node', x = x), txt, info)
  back <- core_text('.read_result', text = paste0('{"mieco_result":1,"value":', txt, '}'))$value
  same_text(back, node_read(json_parse(txt)), info)
}
