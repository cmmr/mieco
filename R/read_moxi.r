# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# read_moxi(). It returns the same object as moxi_read() of the moxi R package
# (github.com/cmmr/moxi, folder r), which mieco doesn't use: the code that
# builds it mirrors r/R/read.R there, with keep_kind() of r/R/types.R. When
# those change, change this file too, then remake the expected results
# (data-raw/expected/read_moxi.r). What mieco's functions take from such an
# object is in moxi_object.r.



#' Read a moxi file
#'
#' A moxi file (<https://github.com/cmmr/moxi>) holds a whole dataset: any
#' number of matrices over one set of samples, the metadata of the samples
#' and features, taxonomies and phylogenetic trees. `read_moxi()` reads it into
#' an object of class `"moxi"`, which mieco's functions take as they take an
#' rbiom or phyloseq object: as `counts`, with its tree and taxonomy, and as
#' `data`.
#'
#' @param file   The name of a moxi file.
#'
#' @param matrix   The name of the matrix that mieco's functions are to use,
#'        such as `"16s"`. All matrices are read in any case: this sets the
#'        object's `attributes$default`. With `NULL`, that stays as the file
#'        has it. Default: `NULL`.
#'
#' @param sparse   Return the matrices that the file stores as sparse as sparse
#'        matrices (`dgCMatrix`, or `lgCMatrix` for `TRUE` and `FALSE`)? They
#'        take less memory when most of the values are zero, and mieco's
#'        functions read them as they are. One that is mostly missing, which the
#'        file stores without its missing cells, is an ordinary matrix in any case:
#'        in a sparse one the cells that it leaves out are zeros. Needs the
#'        \pkg{Matrix} package, which comes with R. Default: `FALSE`, ordinary
#'        matrices.
#'
#' @param verify   Check the file first: every rule of the format, and the
#'        hash that covers all of its bytes, so that any damage is found.
#'        `FALSE` saves the time this takes, for a file that was checked
#'        before. Default: `TRUE`.
#'
#' @return An object of class `"moxi"`, with the contents that `moxi_read()`
#'   of the \pkg{moxi} R package (<https://github.com/cmmr/moxi>) returns, so
#'   it can be used with either package. It is a list, whose parts can be read and
#'   changed like those of any list:
#'
#'   * `version` : The version of the file format.
#'   * `sha256` : The hash that identifies the file, as 64 hexadecimal digits.
#'     It is the one stored in the file, not the one that `sha256sum` gives.
#'   * `attributes` : A named list of what the file says about the dataset,
#'     such as `title`, `data_citation` and `data_license`. `default` is the
#'     name of the matrix to use when none is named; `subject_key` and
#'     `time_key` are the names of columns (see below).
#'   * `axes` : A named list of the samples, of each kind of feature, and of any
#'     other table, such as that of the subjects. An axis has a `role`
#'     (`"sample"`, `"feature"`, `"subject"` or `"other"`) and `fields`, a
#'     data frame of metadata with the names of the samples or features as
#'     row names.
#'   * `matrices` : A named list. A matrix has `values`, with row and column
#'     names; `row_axis` and `col_axis`, the names of its axes; `row_fields`
#'     and `col_fields`, metadata that belong to this matrix only, such as its
#'     sequencing run; and its `attributes`, such as `value_type`. Whole
#'     numbers that the file keeps as integers are integers in R, too. They
#'     are doubles in a sparse matrix, and where one is beyond 2^31 - 1;
#'     `type` is then `"integer"`.
#'   * `trees` : A named list. A tree is kept as the file has it, with the
#'     number of each node's `parent`; it is not a `phylo` object.
#'   * `hierarchies` : A named list of the taxonomies and other
#'     classifications. `levels` are names of columns of the axis's `fields`.
#'   * `history`, `history_info` : The steps that made the data.
#'
#'   The documentation of the \pkg{moxi} package describes every part. The
#'   object also has the class `"mieco"`, after `"moxi"`, so that it prints as
#'   a summary of what it holds whether or not that package is loaded.
#'
#' @section Versions of the format:
#'   This function reads version 0.3 of the format, which is still a draft.
#'   Files of earlier versions are refused: write them again from their sources,
#'   with the current \pkg{moxi} package or program.
#'
#' @section What mieco takes from the object:
#'   Give the object as `counts` or `data` to any function that takes an rbiom
#'   or phyloseq object (see **Input Types** in [bray()]):
#'
#'   * **Counts:** the matrix named by `attributes$default`, or else the only
#'     one. With several matrices and no default, it is an error that lists
#'     their names: give one of them as `matrix`. The samples may be in its
#'     rows or its columns. A matrix of samples by samples (a distance
#'     matrix), or without samples, is an error.
#'   * **Sample metadata** (`data`): the `fields` of the samples of that matrix,
#'     then the metadata that belong to the matrix only; a column whose name
#'     is already taken is named `<matrix>.<name>`.
#'   * **Taxonomy** (`taxonomy = TRUE`, and `feature_groups` naming a rank): the
#'     classification of the matrix's features named `"taxonomy"`, or else
#'     the only one.
#'   * **Tree** (`tree`, when it isn't given): the tree of the matrix's features
#'     named `"phylogeny"`, or else the only one, as a `phylo` object with
#'     its nodes numbered as [read_tree()] numbers them. A branch without a
#'     length gets 0. Unlike with `read_tree()`, the length of the root is
#'     kept, as `root.edge`. A tree given as `tree` is used instead, such as
#'     the same one with another root ([root_midpoint()]).
#'
#'   * **The subject and the time of the samples** (`subjects`, and `states` or
#'     `time`, when a function needs them and they aren't given): the columns
#'     that the object's `subject_key` and `time_key` name, the samples'
#'     own `attributes` before the file's. See **Keys**.
#'   * **Negative controls** (`neg` of [decontam()] and [decontam_not()], when
#'     it isn't given): a column `samp_category` in MIxS's words, when it says
#'     `"negative control"` of a sample.
#'
#'   With several classifications or trees and none of the usual name, none is
#'   used, with a warning. Features that the file leaves out of its tree have
#'   no tip, and the functions that need a tree need one for every feature.
#'
#' @section Keys:
#'   A file can say which columns hold whom each sample is of (`subject_key`)
#'   and when it was taken (`time_key`), whatever they are called. The functions
#'   that need these, [ctf()], [feature_volatility()],
#'   [first_differences()], [first_distances()], [nmit()],
#'   [principal_response_curves()] (`time`), [subject_summary()] (`states` only for
#'   a `measure` over time) and [volatility()], then take them from the object given as
#'   `data`, or else as `counts`: `nmit(x)` is `nmit(x, subjects = 'patient')`, and
#'   its history says the same. An argument that is given is used in any case, `NULL`
#'   too. Functions that can do without subjects never take them so, as they would run
#'   another test: [da_wilcoxon()], say, is paired only when `subjects` is given.
#'
#'   `mieco convert --keys subject=patient time=day` ([mieco_cli()]) writes such a file,
#'   and so does the \pkg{moxi} package. The column of the subjects comes back as text.
#'
#' @section Missing values:
#'   A cell that is missing in the file is `NA`, however the file stores its
#'   matrix, which is not the same as zero. Sequence counts normally have none. Many of mieco's functions
#'   refuse a table with `NA`, and the results of others are `NA` for the
#'   samples that have one: first replace them, or leave out their features, as
#'   suits the data. Missing metadata are `NA` too; see [mieco_missing] for how
#'   they are handled.
#'
#' @section Writing files:
#'   mieco only reads studies from moxi files; its own results it writes and reads
#'   too ([write_result()]). The \pkg{moxi} R package also writes studies,
#'   makes such objects from matrices and data frames, and turns their trees
#'   into `phylo` objects; mieco doesn't need it.
#'
#' @seealso [read_tree()], for a tree in a file of its own; [count_rollup()].
#'
#' @export
#' @examples
#'     # `ex_counts` and `ex_tree`, with made-up sample metadata.
#'     file <- system.file('extdata', 'example.moxi', package = 'mieco')
#'     x    <- read_moxi(file)
#'     x
#'
#'     x$matrices[['16s']]$values
#'     x$axes$sample$fields
#'
#'     # The object goes straight into mieco's functions.
#'     faith(x)
#'     count_rollup(x, 'Phylum')
#'     permanova(bray(x), ~ age, data = x)
#'
#'     # And wherever a tree is wanted, it stands for its tree.
#'     root_midpoint(x)
#'
read_moxi <- function (file, matrix = NULL, sparse = FALSE, verify = TRUE) {

  validate_args()
  if (sparse) need_package('Matrix', 'read_moxi')

  # Everything but the cells. In `d`, records are numbered from 0 and entries
  # from 1 (see the top of src/moxi/moxi_r_read.c).
  d    <- moxi_try(file, .Call(C_moxi_r_directory, file, verify, 2L))
  axis <- moxi_members(d$axes,     'name', '')
  mats <- moxi_members(d$matrices, 'name', '')

  if (!is.null(matrix) && !enc2utf8(matrix) %in% mats)
    stop_input(
      '`file` has no matrix "', matrix, '". ',
      if (length(mats)) paste0('It has: ', paste0('"', mats, '"', collapse = ', '), '.') else 'It has none.',
      arg = 'matrix' )

  # The fields and attributes of one owner, such as matrix 0.
  attrs  <- moxi_by_owner(d$attributes)
  fields <- moxi_by_owner(d$fields)
  for (i in seq_along(d$fields)) d$fields[[i]]$number <- i - 1L
  table_of <- function (type, owner, ids)
    moxi_read_table(d$fields[fields[[paste(type, owner)]]], ids, attrs, d$attributes)
  attributes_of <- function (type, owner)
    moxi_read_attributes(d$attributes[attrs[[paste(type, owner)]]])

  x <- list(
    version      = paste(d$version, collapse = '.'),
    sha256       = d$sha256,
    attributes   = attributes_of('file', 0L),
    axes         = list(),
    matrices     = list(),
    trees        = list(),
    hierarchies  = list(),
    history      = NULL,
    history_info = list() )

  x$axes <- lapply(seq_along(d$axes), function (i) {
    tab <- table_of('axis', i - 1L, d$axes[[i]]$ids)
    list(
      role       = d$axes[[i]]$role,
      fields     = tab$fields,
      field_info = tab$info,
      attributes = attributes_of('axis', i - 1L) )
  })
  names(x$axes) <- axis

  x$matrices <- lapply(seq_along(d$matrices), function (i) {
    m    <- d$matrices[[i]]
    side <- function (axis, map) {
      ids <- d$axes[[axis + 1L]]$ids
      if (is.null(map)) ids else ids[map]
    }
    ids    <- list(side(m$row_axis, m$row_map), side(m$col_axis, m$col_map))
    row    <- table_of('matrix_rows', i - 1L, ids[[1L]])
    col    <- table_of('matrix_cols', i - 1L, ids[[2L]])
    # (Not as sparse where the cells that aren't stored are missing: to most of what
    # reads such a matrix, they would be zeros.)
    values <- moxi_read_cells(file, i - 1L, sparse && identical(m$implicit, 'zero'), ids)
    list(
      row_axis       = axis[[m$row_axis + 1L]],
      col_axis       = axis[[m$col_axis + 1L]],
      values         = values,
      type           = if (m$type %in% MOXI_INTEGERS && !is.integer(values)) 'integer',
      symmetric      = m$symmetric,
      implicit       = if (isS4(values)) m$implicit,
      row_fields     = if (length(row$fields)) row$fields,
      row_field_info = row$info,
      col_fields     = if (length(col$fields)) col$fields,
      col_field_info = col$info,
      attributes     = attributes_of('matrix', i - 1L) )
  })
  names(x$matrices) <- mats

  x$trees <- lapply(seq_along(d$trees), function (i) {
    t <- d$trees[[i]]
    list(
      axis       = axis[[t$axis + 1L]],
      rooted     = t$rooted,
      parent     = t$parent,
      length     = t$length,
      label      = t$label,
      support    = t$support,
      attributes = attributes_of('tree', i - 1L) )
  })
  names(x$trees) <- moxi_members(d$trees, 'name', '')

  field <- moxi_members(d$fields, 'name', '')
  x$hierarchies <- lapply(seq_along(d$hierarchies), function (i) {
    h <- d$hierarchies[[i]]
    list(
      axis       = axis[[h$axis + 1L]],
      levels     = field[h$fields + 1L],
      confidence = field[h$confidence + 1L],
      attributes = attributes_of('hierarchy', i - 1L) )
  })
  names(x$hierarchies) <- moxi_members(d$hierarchies, 'name', '')

  steps <- table_of('history', 0L, NULL)
  if (length(steps$fields)) x['history'] <- list(steps$fields)
  x$history_info <- steps$info

  if (!is.null(matrix)) x$attributes[['default']] <- enc2utf8(matrix)

  structure(x, class = c('moxi', 'mieco'))
}



# Runs `expr`, a .Call() that reads `file`. The C code's errors have classes
# (see the top of src/moxi/moxi_r_read.c): what is wrong with the file is an
# input error, and a lack of memory isn't. Anything else, such as R's own "cannot
# allocate vector", says nothing about the file and passes unchanged.
moxi_try <- function (file, expr) {
  text     <- function (e) paste0('Can\'t read `file` ("', file, '"): ', conditionMessage(e), '.')
  bad_file <- function (e) stop_input(text(e), arg = 'file')
  tryCatch(
    expr,
    moxi_invalid     = bad_file,
    moxi_unsupported = bad_file,
    moxi_limit       = bad_file,
    moxi_io          = bad_file,
    moxi_memory      = function (e) stop_mieco(text(e)) )
}


# One member of every record in a list.
moxi_members <- function (records, name, template) vapply(records, `[[`, template, name)


# The positions of each owner's records, named "<owner_type> <owner>".
moxi_by_owner <- function (records) {
  split(seq_along(records), paste(moxi_members(records, 'owner_type', ''), moxi_members(records, 'owner', 0L)))
}


# The attributes of one owner as a named list. A sequence of one element is
# marked with I(), but not where the format says that the key's value is always a
# sequence.
moxi_read_attributes <- function (records) {
  if (!length(records)) return (list())
  out <- lapply(records, function (r) {
    v <- moxi_keep_kind(r$value, r$type, r$logical)
    if (!r$scalar && length(v) == 1L && r$key_type != 'strings') v <- I(v)
    v
  })
  names(out) <- moxi_members(records, 'key', '')
  out
}


# The fields of one owner: `fields`, a data frame with the row names `ids`;
# and `info`, what doesn't fit in one, by field.
moxi_read_table <- function (records, ids, attrs, attributes) {

  columns <- lapply(records, function (r) moxi_keep_kind(r$values, r$type, r$logical))
  info    <- lapply(records, function (r) {
    out <- list()
    if (!is.null(r$reason)) out$reason <- r$reason
    a <- attrs[[paste('field', r$number)]]
    if (!is.null(a)) out$attributes <- moxi_read_attributes(attributes[a])
    out
  })
  names(columns) <- names(info) <- moxi_members(records, 'name', '')

  info <- info[lengths(info) > 0L]
  if (!length(info)) info <- list()

  rows <- if (!is.null(ids)) ids else .set_row_names(if (length(columns)) length(columns[[1L]]) else 0L)
  list(fields = structure(columns, row.names = rows, class = 'data.frame'), info = info)
}


# The cells of the matrix numbered `no`, with the dimnames `ids`.
moxi_read_cells <- function (file, no, sparse, ids) {

  if (!sparse) {
    x <- moxi_try(file, .Call(C_moxi_r_matrix, file, no, 0L))
    dimnames(x) <- ids
    return (x)
  }

  # Compressed columns. Rows are numbered from 0.
  s <- moxi_try(file, .Call(C_moxi_r_matrix, file, no, 3L))
  Matrix::sparseMatrix(
    i = s$j, p = s$p, x = if (is.logical(s$x)) s$x else as.double(s$x),
    dims = s$dim, dimnames = ids, index1 = FALSE )
}


# The file's types that hold integers.
MOXI_INTEGERS <- c('int8', 'int16', 'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64')


# `x` with the attribute `moxi_type`, "integer", when it holds integers but is a
# double vector, because one of them doesn't fit an R integer; or when it is a
# list of such vectors. `type` and `logical` are the C code's: for a list, of two
# elements, "list" and what is in it.
moxi_keep_kind <- function (x, type, logical) {
  n <- length(type)
  if (logical[[n]] == 'none' && type[[n]] %in% MOXI_INTEGERS)
    if (any(vapply(if (n == 1L) list(x) else x, is.double, NA)))
      attr(x, 'moxi_type') <- 'integer'
  x
}
