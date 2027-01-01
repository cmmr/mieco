# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Result files for R's users: the files that the command-line program writes with
# --result and Python's mieco with Result.save(), which the core writes and
# reads (cli_result_write() and cli_result_read(), R/cli_files.r).



#' Write and Read Results
#'
#' `write_result()` writes a result of any of mieco's functions to a file, and
#' `read_result()` reads it back: the same object, to the last bit, with its
#' attributes and the history that [methods_text()] tells. Unlike
#' [saveRDS()]'s, the file can be read without R: by mieco's Python package
#' (`mieco.read_result()`), by its command-line program ([mieco_cli()], whose
#' `--result` files these are), and by any program that reads moxi files.
#'
#' @param x   A result: what any of mieco's functions returned, such as distances, an
#'        ordination, a table of tests, a normalized table of counts, or a tree.
#'
#' @param file   The name of a file. `write_result()` replaces the file if there is
#'        one, and gzips it when the name ends in `.gz`; `read_result()` takes a
#'        gzipped one too. The usual ending is `.moxi`.
#'
#' @return `write_result()` returns `file`, invisibly. `read_result()` returns the
#'   result.
#'
#' @section What is in the file:
#'   A result file is a moxi file (<https://github.com/cmmr/moxi>). Beside the result
#'   itself, it has the result's numbers as the format's own matrices and
#'   tables where they have a place there: distances and coordinates are matrices, and
#'   alpha diversities are columns of the samples' metadata, for [read_moxi()] and
#'   other programs. It also has the sentences and references of [methods_text()].
#'
#'   Its history has a step for the function: the arguments, what to cite, and
#'
#'   * `time`: when the file was written.
#'   * `environment`: what it was written with, as JSON: the operating system and the
#'     architecture, the versions of mieco, of its core and of R, and those of the packages that
#'     take part.
#'   * `duration`: the seconds that the function's call took. It is known for the results of
#'     the last 64 calls of a session, and missing for any other, such as one that [readRDS()] gave.
#'
#'   So two files of one result have the same content, but not the same bytes. Where output
#'   has to be the same on every run, set the environment variable `SOURCE_DATE_EPOCH`, seconds
#'   since 1970: the time is then that, and no duration is written.
#'
#'   The table of counts that a result was made from isn't in it, unless the
#'   command-line program wrote it.
#'
#' @section What a file can't hold:
#'   Functions, environments, and R objects of other packages' own types, such as the
#'   model that `ord_surface(keep_gam = TRUE)` keeps: they are an error. A formula
#'   comes back without the environment that it was written in, so that its
#'   variables are looked for in `data` alone.
#'
#' @seealso [read_moxi()] and [read_biom()], for tables of counts; [result_parts()].
#'
#' @export
#' @examples
#'     file <- tempfile(fileext = '.moxi')
#'     ord  <- pcoa(bray(ex_counts))
#'     write_result(ord, file)
#'
#'     back <- read_result(file)
#'     identical(back, ord)
#'     cat(methods_text(back))
#'
write_result <- function (x, file) {

  if (missing(x)) stop_input('`x` is required: a result of one of mieco\'s functions.', arg = 'x')
  force(x)
  result_file_name(file)
  tryCatch(
    cli_result_write(x, NULL, file),
    mieco_cli_unsupported = function (e) stop_input(sub('which this result has.', 'which `x` has.', conditionMessage(e), fixed = TRUE), arg = 'x') )
  invisible(file)
}


#' @rdname write_result
#' @export
read_result <- function (file) {

  result_file_name(file)
  open <- cli_open(file, 'file')
  if (open$kind != 'moxi') stop_input('`file` is not a result file, which is a moxi file.', arg = 'file')
  got <- cli_result_read(file, 'file', open)
  if (is.null(got)) stop_input('`file` is a moxi file without a result: read it with read_moxi().', arg = 'file')
  got$value
}

result_file_name <- function (file) {
  if (missing(file) || !is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file) || file == '-')
    stop_input('`file` must be the name of a file.', arg = 'file')
}
