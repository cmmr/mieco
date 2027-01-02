# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Tables in the BIOM format (biom-format.org), as JSON (BIOM 1.0) and as text:
# read and written by the core with moxi's library (src/core/moxi_read.c,
# moxi_write.c), in which such a table is a dataset like that of a moxi file.



#' Read and Write BIOM Tables
#'
#' BIOM is the format in which QIIME, `biom-format` and other tools keep count
#' tables. `read_biom()` reads both of its forms that are text: JSON (BIOM 1.0),
#' and the classic table, which begins with `#OTU ID` and which `biom convert
#' --to-tsv` writes. `write_biom()` writes them.
#'
#' @param file   The name of a file. `read_biom()` takes a gzipped one too, and
#'        `write_biom()` writes one when the name ends in `.gz`.
#'
#' @param sparse   Return the counts as a sparse matrix? See [read_moxi()].
#'        Default: `FALSE`.
#'
#' @param counts   A count table: a matrix with a row per sample, or an rbiom,
#'        phyloseq, SummarizedExperiment or moxi object, whose sample metadata and
#'        taxonomy are written with it.
#'
#' @param data   Sample metadata: a data frame with the names of the samples as
#'        row names, or in their order. Only written as JSON. Default: `NULL`, what
#'        `counts` holds.
#'
#' @param taxonomy   The taxonomy of the features: a matrix or data frame with a
#'        column per rank, or a vector of `";"`-separated lineages. Default:
#'        `NULL`, what `counts` holds.
#'
#' @param format   `"json"` or `"table"`, the classic table. Default: `"json"`.
#'
#' @param margin   The margin of `counts` that has the samples: `1` for rows, `2`
#'        for columns. Ignored for an object that says it itself. Default: `1`.
#'
#' @return `read_biom()` returns an object of class `"moxi"`, as [read_moxi()]
#'   does, which mieco's functions take as `counts` and as `data`. Its
#'   matrix is called `"counts"`, with the samples in rows; metadata of
#'   the samples and of the features are the `fields` of the axes `"samples"` and
#'   `"features"`; and the taxonomy is the hierarchy `"taxonomy"`.
#'   `write_biom()` returns `file`, invisibly.
#'
#' @section What is read:
#'   * **Counts.** Numbers written without a decimal point or an exponent are
#'     integers, as is a JSON table of the type `"int"`; `5.0` is a double.
#'     An empty cell, `NA`, `NaN` and JSON's `null` are missing values.
#'   * **Taxonomy.** The metadata of the features called `taxonomy` (or `taxon`,
#'     `lineage`, `ConsensusLineage`, `classification`), and in a classic table
#'     the last column when it has such a name, are taken apart into ranks:
#'     `k__Bacteria; p__Firmicutes` gives a `Kingdom` and a `Phylum`. Placeholders
#'     such as `g__`, `Unassigned` and `unclassified` are missing values.
#'     `taxonomy = TRUE`, and `feature_groups` with the name of a rank, then work
#'     as with any other object that holds a taxonomy.
#'     In JSON, such metadata whose values are numbers are no taxonomy, but a
#'     column like any other.
#'   * Two samples, or two features, of one name are an error. Two columns of
#'     metadata whose names differ in letter case alone, `Site` and `site`, become
#'     `Site` and `site_1`, with a warning: letter case tells no two apart in a
#'     moxi object.
#'
#' @section BIOM 2:
#'   BIOM 2.0 and 2.1 are HDF5 files, which mieco neither reads nor writes: that
#'   needs a library that is larger than mieco. `biom convert -i table.biom -o
#'   table.json --to-json` makes a file that `read_biom()` reads.
#'
#' @section What is written:
#'   What the format has no place for is left out: a tree, and metadata that are
#'   dates or factors as such (their text is written). Of a moxi object, a message
#'   lists what was: its other matrices and tables, attributes, the history. A moxi file keeps all of
#'   it: `mieco convert` ([mieco_cli()]) writes one. A missing count is `null` in
#'   JSON, which other programs may refuse, and `NA` in a classic table. The time in
#'   a JSON file is the current one, or that of the environment variable
#'   `SOURCE_DATE_EPOCH` where output has to be the same on every run.
#'
#' @seealso [read_moxi()], for a format that holds more; [read_tree()].
#'
#' @export
#' @examples
#'     file <- tempfile(fileext = '.biom')
#'     tax  <- c(Kingdom = 'Bacteria', Phylum = 'Bacteroidetes')
#'     tax  <- matrix(tax, ncol(ex_counts), 2, byrow = TRUE,
#'                    dimnames = list(colnames(ex_counts), names(tax)))
#'     write_biom(ex_counts, file, taxonomy = tax)
#'
#'     x <- read_biom(file)
#'     x
#'     shannon(x)
#'     count_rollup(x, 'Phylum')
#'
#'     # The classic table.
#'     write_biom(x, file, format = 'table')
#'     readLines(file)
#'
read_biom <- function (file, sparse = FALSE) {

  validate_args()
  if (sparse) need_package('Matrix', 'read_biom')
  open <- cli_open(file, 'file')
  if (open$kind == 'moxi') stop_input('`file` is a moxi file: read it with read_moxi().', arg = 'file')
  path <- tempfile(fileext = '.moxi')
  on.exit(unlink(path))
  biom_to_moxi(if (open$form == 'hdf5') open$bytes else cli_text(file, 'file', open), path, file, 'file', '`file`')
  biom_object(read_moxi(path, sparse = sparse, verify = FALSE))
}


#' @rdname read_biom
#' @export
write_biom <- function (counts, file, data = NULL, taxonomy = NULL, format = c('json', 'table'), margin = 1L) {

  given <- counts
  validate_counts()
  validate_margin()
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file))
    stop_input('`file` must be the name of a file.', arg = 'file')
  if (missing(format)) format <- 'json'
  if (!is.character(format) || length(format) != 1L || !format %in% c('json', 'table'))
    stop_input('`format` must be "json" or "table".', arg = 'format')

  if (is.null(taxonomy)) {
    if (inherits(given, OBJECTS)) taxonomy <- native_taxonomy(given)
    if (identical(taxonomy, NA)) taxonomy <- NULL
  }
  if (!is.null(taxonomy)) taxonomy <- taxonomy_table(taxonomy, dimnames(counts)[[3L - margin]], given)
  data <- sample_data(if (is.null(data) && inherits(given, OBJECTS)) given else data)
  if (!is.data.frame(data)) data <- if (!is.null(data)) stop_input('`data` must be a data frame.', arg = 'data')

  lacks <- if (inherits(given, 'moxi')) moxi_leaves(given)
  text  <- biom_convert(list(counts = counts, margin = as.integer(margin), data = data, taxonomy = taxonomy, lacks = lacks), format)
  cli_write(file, function (add) add(text))
  invisible(file)
}


# What the start of a file says of the BIOM format: 'json' for `{`, 'table' for a
# header that begins with `#OTU ID`, 'hdf5', or ''. mi_biom_form() of
# src/core/moxi_read.c.
biom_form <- function (bytes) {
  starts <- function (x, with) length(x) >= length(with) && identical(x[seq_along(with)], with)
  if (starts(bytes, as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0D, 0x0A, 0x1A, 0x0A)))) return ('hdf5')
  if (starts(bytes, BOM)) bytes <- bytes[-(1:3)]
  # (As much as the comments before a header can take.)
  bytes <- bytes[seq_len(min(65536L, length(bytes)))]
  if (any(bytes == 0)) return ('')
  text  <- rawToChar(bytes)
  if (grepl('^[ \t\r\n]*[{]', text, useBytes = TRUE)) return ('json')
  lines <- strsplit(text, '[\r\n]', useBytes = TRUE)[[1L]]
  lines <- lines[nzchar(lines, keepNA = FALSE) & !(startsWith(lines, '#') & !grepl('\t', lines, fixed = TRUE, useBytes = TRUE))]
  if (length(lines) && any(startsWith(lines[[1L]], c('#OTU ID\t', '#OTUID\t')))) 'table' else ''
}


# The BIOM table that `text` holds (or the bytes of an HDF5 file, which are
# refused) as the moxi file `path`. `file`, `arg` and `label` are for errors.
biom_to_moxi <- function (text, path, file, arg, label) {
  if (is.raw(text)) {
    text <- rawToChar(text[1:8])   # (Its signature, by which it is refused.)
    Encoding(text) <- 'bytes'
  }
  biom_convert(list(text = text, file = file, arg = arg, label = label), 'moxi', path)
}

# A moxi object without what is said of the file that it went through.
biom_object <- function (x) {
  x['sha256'] <- list(NULL)
  x$attributes[c('file_written', 'file_writer')] <- NULL
  if (!length(x$attributes)) x$attributes <- list()
  x
}


# A study as text of the BIOM format, JSON or a classic table, or as the moxi
# file `out`. `from`: `counts`, `margin`, `data`, `taxonomy` and `tree`; or the
# `text` of a BIOM table, or the `file` of a moxi file, with a `matrix` of it. `began`: when
# the conversion did (seconds()).
biom_convert <- function (from, to, out = NULL, began = seconds()) {
  from <- c(from, list(to = to, binding = step_binding(), duration = seconds() - began, out = if (!is.null(out)) enc2utf8(normalizePath(out, mustWork = FALSE)), date = file_time()))
  text <- .Call(C_mieco_call, '.convert', from[!vapply(from, is.null, NA)], cpu_limits())
  invisible(text)
}


# The time that a file says it was written, in microseconds since 1970: now, or
# what the environment says where output has to be the same on every run
# (reproducible-builds.org).
file_time <- function () {
  epoch <- Sys.getenv('SOURCE_DATE_EPOCH')
  if (grepl('^[0-9]+$', epoch)) as.numeric(epoch) * 1e6 else floor(as.numeric(Sys.time())) * 1e6
}
