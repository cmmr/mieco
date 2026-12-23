# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Read a moxi file
#'
#' A moxi file (<https://github.com/cmmr/moxi>) holds a whole dataset: any
#' number of matrices over one set of samples, the metadata of the samples
#' and features, taxonomies and phylogenetic trees. `read_moxi()` reads one
#' matrix and everything that goes with it, in the form that mieco's functions
#' take: a count table, its sample metadata, its taxonomy and its tree.
#'
#' @param file   The name of a moxi file.
#'
#' @param matrix   The name of the matrix to read, such as `"16s"`. With
#'        `NULL`, the matrix that the file names as its default, or else its
#'        only one. If there are several and no default, the error lists their
#'        names. Default: `NULL`.
#'
#' @param sparse   Return `counts` as a sparse matrix (a `dgCMatrix`), whether
#'        or not the file stores it as one? It takes less memory when most of
#'        the values are zero, and mieco's functions read it as it is. Needs the
#'        \pkg{Matrix} package, which comes with R. Default: `FALSE`, an
#'        ordinary matrix.
#'
#' @param verify   Check the file first: every rule of the format, and the
#'        hash that covers all of its bytes, so that any damage is found.
#'        `FALSE` saves the time this takes, for a file that was checked
#'        before. Default: `TRUE`.
#'
#' @return A list with the elements below. An element that the file has nothing
#'   for is `NULL`.
#'
#'   * `counts` : The matrix, with the samples in rows and the features in
#'     columns, both named, whichever way the file stores it. The values are
#'     as stored (`TRUE` and `FALSE` as 1 and 0): counts, or proportions or
#'     intensities if that is what the file holds. In an ordinary matrix, whole
#'     numbers are integers, unless the type they are stored as has values
#'     that R's integers can't hold.
#'   * `data` : A data frame of sample metadata, with a row for each row of
#'     `counts`, in the same order, and the samples as row names. Categories
#'     are factors, dates are `Date`, and times are `POSIXct` in UTC.
#'     Metadata that belongs to this matrix only, such as its sequencing run,
#'     comes after the rest; a column whose name is already taken is named
#'     `<matrix>.<name>`.
#'   * `taxonomy` : A character matrix with a row for each column of `counts`,
#'     in the same order, and a column for each rank, highest first. `NA`
#'     marks a rank that isn't assigned.
#'   * `tree` : A `phylo` object, as [read_tree()] returns.
#'   * `features` : A data frame of all other metadata of the features, such
#'     as their sequences, with a row for each column of `counts`.
#'   * `matrix` : The name of the matrix.
#'   * `attributes` : A named list of what the file says about the dataset,
#'     such as `title`, `data_citation` and `data_license`.
#'   * `matrix_attributes` : The same for the matrix, such as `value_type` and
#'     `normalization`.
#'   * `sha256` : The hash that identifies the file, as 64 hexadecimal digits.
#'     It is the one stored in the file, not the one that `sha256sum` gives.
#'
#' @section Which matrices can be read:
#'   One dimension of the matrix must be the samples, and the other must not
#'   be: features, or anything else, such as the axes of an ordination. A
#'   matrix of samples by samples (a distance matrix), or without samples, is
#'   an error of class `mieco_input_error`, as are a file that isn't a valid
#'   moxi file and a `matrix` that it doesn't have.
#'
#' @section Missing values:
#'   A cell that the file marks as missing is `NA` in `counts`, which is not the
#'   same as zero. Sequence counts normally have none. Many of mieco's
#'   functions refuse a table with `NA`, and the results of others are `NA`
#'   for the samples that have one: first replace them, or leave out their
#'   features, as suits the data. Missing metadata are `NA` too; see
#'   [mieco_missing] for how they are handled.
#'
#' @section Taxonomy and tree:
#'   The taxonomy is the classification of the features named `"taxonomy"`, or
#'   else the only one, and the tree is the one named `"phylogeny"`, or else
#'   the only one. With several and none of that name, the element is `NULL`,
#'   with a warning. The ranks of other classifications are columns of
#'   `features`.
#'
#'   The features that the file leaves out of its tree have no tip, and the
#'   functions that need a tree need every feature to have one: give them
#'   `x$counts[, colnames(x$counts) %in% x$tree$tip.label]`. Tips are matched
#'   to the features by name; their order is the tree's.
#'
#'   As [read_tree()] does, a branch without a length gets 0, and
#'   `edge.length` is left out if every length is 0. Unlike there, the length of
#'   the root is kept, as `root.edge`. Support values are the `node.label` of a
#'   tree whose nodes have no labels. The results of [faith()] and most
#'   UniFrac variants depend on where the tree is rooted: root an unrooted
#'   tree first, e.g. with [root_midpoint()].
#'
#' @section Everything else in the file:
#'   The other matrices, the processing history, the units and descriptions of
#'   the metadata columns, and the reasons why values are missing are not
#'   returned. The \pkg{moxi} R package (<https://github.com/cmmr/moxi>) reads
#'   and writes whole files; mieco doesn't need it.
#'
#' @seealso [read_tree()], for a tree in a file of its own; [count_rollup()].
#'
#' @export
#' @examples
#'     # `ex_counts` and `ex_tree`, with made-up sample metadata.
#'     file <- system.file('extdata', 'example.moxi', package = 'mieco')
#'     x    <- read_moxi(file)
#'
#'     x$counts
#'     x$data
#'     x$taxonomy
#'
#'     # The pieces go straight into mieco's functions.
#'     faith(x$counts, x$tree)
#'     dm <- bray(x$counts)
#'     permanova(dm, ~ age, x$data)
#'     count_rollup(x$counts, x$taxonomy[, 'Phylum'])
#'
read_moxi <- function (file, matrix = NULL, sparse = FALSE, verify = TRUE) {

  validate_args()
  if (sparse) need_package('Matrix', 'read_moxi')

  # Everything but the cells. In `d`, records are numbered from 0 and entries
  # from 1 (see the top of src/moxi/moxi_r_read.c).
  d  <- moxi_try(file, .Call(C_moxi_r_directory, file, verify, 2L))
  no <- moxi_matrix_number(d, matrix)
  m  <- d$matrices[[no + 1L]]

  #________________________________________________________
  # Which side of the matrix are the samples?
  #________________________________________________________
  axes <- c(m$row_axis, m$col_axis)
  is_s <- vapply(d$axes[axes + 1L], `[[`, '', 'role') == 'sample'
  if (sum(is_s) != 1L)
    stop_input(
      sprintf(
        'The matrix "%s" is a table of "%s" by "%s". read_moxi() reads tables of samples by features: one dimension, and only one, must be the samples.',
        m$name, d$axes[[axes[[1L]] + 1L]]$name, d$axes[[axes[[2L]] + 1L]]$name ),
      arg = 'matrix' )

  flip  <- is_s[[2L]]
  sides <- list(
    list(axis = m$row_axis, map = m$row_map, own = 'matrix_rows'),
    list(axis = m$col_axis, map = m$col_map, own = 'matrix_cols') )
  if (flip) sides <- rev(sides)

  ids <- lapply(sides, function (s) {
    id <- d$axes[[s$axis + 1L]]$ids
    if (is.null(s$map)) id else id[s$map]
  })


  #________________________________________________________
  # The parts of the features' metadata with a place of their own
  #________________________________________________________
  s   <- sides[[2L]]
  hie <- moxi_pick(d$hierarchies, s$axis, 'taxonomy',  'classification')
  phy <- moxi_pick(d$trees,       s$axis, 'phylogeny', 'tree')

  taxonomy <- NULL
  if (!is.null(hie)) {
    ranks    <- d$fields[hie$fields + 1L]
    taxonomy <- do.call(cbind, lapply(ranks, function (f) as.character(f$values)))
    if (!is.null(s$map)) taxonomy <- taxonomy[s$map, , drop = FALSE]
    dimnames(taxonomy) <- list(ids[[2L]], vapply(ranks, `[[`, '', 'name'))
  }


  list(
    counts            = moxi_counts(file, no, sparse, flip, ids),
    data              = moxi_table(d, sides[[1L]], no, ids[[1L]], m$name),
    taxonomy          = taxonomy,
    tree              = if (!is.null(phy)) moxi_phylo(phy, d$axes[[s$axis + 1L]]$ids),
    features          = moxi_table(d, s, no, ids[[2L]], m$name, skip = hie$fields),
    matrix            = m$name,
    attributes        = moxi_attributes(d, 'file', 0L),
    matrix_attributes = moxi_attributes(d, 'matrix', no),
    sha256            = d$sha256 )
}



# Runs `expr`, a .Call() that reads `file`: what the C code says is wrong with
# the file is an input error.
moxi_try <- function (file, expr) {
  tryCatch(expr, error = function (e) {
    msg <- paste0('Can\'t read `file` ("', file, '"): ', conditionMessage(e), '.')
    if (grepl('out of memory|cannot allocate', msg)) stop_mieco(msg)
    stop_input(msg, arg = 'file')
  })
}


# The number, from 0, of the matrix named `name`; for NULL, the rule of the
# format's section 15.1 (the file's default, else its only matrix).
moxi_matrix_number <- function (d, name) {

  names <- vapply(d$matrices, `[[`, '', 'name')
  if (!length(names)) stop_input('`file` has no matrices.', arg = 'file')
  have  <- paste0('"', names, '"', collapse = ', ')

  if (is.null(name)) {
    if (!is.na(d$default_matrix)) return (d$default_matrix)
    stop_input(
      '`file` has ', length(names), ' matrices and names no default. ',
      'Give one of them as `matrix`: ', have, '.', arg = 'matrix' )
  }

  no <- match(enc2utf8(name), names)
  if (is.na(no))
    stop_input('`file` has no matrix "', name, '". It has: ', have, '.', arg = 'matrix')
  no - 1L
}


# The tree or classification (`what`) in `records` for the entries of an
# axis: the one with the format's usual name, else the only one, else NULL.
moxi_pick <- function (records, axis, name, what) {

  records <- records[vapply(records, `[[`, 0L, 'axis') == axis]
  if (length(records) <= 1L) return (if (length(records)) records[[1L]])

  names <- vapply(records, `[[`, '', 'name')
  if (name %in% names) return (records[[match(name, names)]])
  warning(
    'The features have ', length(names), ' ', what, 's and none is named "', name,
    '", so none was read: ', name_list(names), '.', call. = FALSE )
  NULL
}


# The matrix numbered `no`, samples in rows; `flip` when the file has them in
# columns. `ids`: the names of the samples, then of the features.
moxi_counts <- function (file, no, sparse, flip, ids) {

  if (!sparse) {
    x <- moxi_try(file, .Call(C_moxi_r_matrix, file, no, if (flip) 1L else 0L))
    if (is.logical(x)) storage.mode(x) <- 'integer'
    dimnames(x) <- ids
    return (x)
  }

  # The file's rows, compressed; its columns are numbered from 0. Turned
  # around, they are the compressed columns that a dgCMatrix keeps.
  x   <- moxi_try(file, .Call(C_moxi_r_matrix, file, no, 2L))
  val <- as.double(x$x)
  n   <- lengths(ids)
  if (flip) Matrix::sparseMatrix(i = x$j, p = x$p, x = val, dims = n, dimnames = ids, index1 = FALSE)
  else      Matrix::sparseMatrix(j = x$j, p = x$p, x = val, dims = n, dimnames = ids, index1 = FALSE)
}


# The metadata of one side of the matrix numbered `no` (`side`: its axis,
# the map from its rows to the axis's entries, and the owner of the matrix's
# own columns), as a data frame with the rows `ids`; NULL when there is none.
# `skip`: numbers of fields to leave out.
moxi_table <- function (d, side, no, ids, matrix, skip = NULL) {

  owner <- vapply(d$fields, `[[`, 0L, 'owner')
  type  <- vapply(d$fields, `[[`, '', 'owner_type')
  names <- vapply(d$fields, `[[`, '', 'name')

  shared <- setdiff(which(type == 'axis' & owner == side$axis), skip + 1L)
  own    <- which(type == side$own & owner == no)
  if (!length(shared) && !length(own)) return (NULL)

  taken        <- names[own] %in% names[shared]
  own_names    <- names[own]
  own_names[taken] <- paste(matrix, own_names[taken], sep = '.')

  cols <- c(
    lapply(d$fields[shared], function (f) {
      v <- moxi_value(f$values, d$axes)
      if (is.null(side$map)) v else v[side$map]
    }),
    lapply(d$fields[own], function (f) moxi_value(f$values, d$axes)) )
  names(cols) <- make.unique(c(names[shared], own_names))

  structure(cols, row.names = ids, class = 'data.frame')
}


# The attributes of the file or of a matrix as a named list, or NULL.
moxi_attributes <- function (d, owner_type, owner) {
  mine <- vapply(d$attributes, function (a) a$owner_type == owner_type && a$owner == owner, NA)
  if (!any(mine)) return (NULL)
  mine <- d$attributes[mine]
  out  <- lapply(mine, function (a) moxi_value(a$value, d$axes))
  names(out) <- vapply(mine, `[[`, '', 'key')
  out
}


# A metadata value, where numbers of entries of an axis (the format's type
# "ref", such as each sample's control) become the entries' names.
moxi_value <- function (v, axes) {
  if (is.list(v)) return (lapply(v, moxi_value, axes))
  axis <- attr(v, 'moxi_ref', exact = TRUE)
  if (is.null(axis)) return (v)
  axes[[match(axis, vapply(axes, `[[`, '', 'name'))]]$ids[as.vector(v)]
}


#------------------------------------------------------------------------------
# A stored tree as a phylo object, numbered as read_tree() numbers its trees:
# the edges in preorder, the tips 1..K and the internal nodes K + 1.. in the
# order of their edges. The file has only each node's parent, and not an
# order of siblings: they come in the order of their first tips among `ids`,
# the names of the axis's entries.
#
# `t$parent`: nodes 1..n are the n entries of the axis, NA for one that isn't in
# the tree; the internal nodes follow, each after its children, the root last.
#------------------------------------------------------------------------------
moxi_phylo <- function (t, ids) {

  n      <- length(ids)
  parent <- as.integer(t$parent)
  nodes  <- length(parent)
  root   <- nodes
  if (nodes <= n) return (NULL)   # no entry is in the tree

  # Children before parents: each clade's first tip and its number of edges,
  # its own included.
  child <- which(!is.na(parent))
  first <- c(seq_len(n), rep(nodes, nodes - n))
  size  <- rep(1L, nodes)
  for (i in child) {
    p <- parent[[i]]
    if (first[[i]] < first[[p]]) first[[p]] <- first[[i]]
    size[[p]] <- size[[p]] + size[[i]]
  }

  # Parents before children: each edge's row, so that a clade's edges are a
  # run of rows after its own. `last`: the last row used so far in a clade.
  row <- last <- integer(nodes)
  for (i in child[order(-parent[child], first[child])]) {
    p <- parent[[i]]
    row[[i]]  <- last[[i]] <- last[[p]] + 1L
    last[[p]] <- last[[p]] + size[[i]]
  }
  child <- child[order(row[child])]

  tips   <- child[child <= n]
  inner  <- c(root, child[child > n])
  number <- integer(nodes)
  number[c(tips, inner)] <- seq_along(c(tips, inner))

  tree <- list(
    edge      = cbind(number[parent[child]], number[child], deparse.level = 0L),
    Nnode     = length(inner),
    tip.label = ids[tips] )

  len <- t$length
  if (!is.null(len)) {
    len[is.na(len)] <- 0
    if (any(len[child] != 0)) tree$edge.length <- len[child]
  }

  lab <- if (!is.null(t$label)) t$label else if (!is.null(t$support)) as.character(t$support)
  if (!is.null(lab)) {
    lab <- lab[inner - n]
    lab[is.na(lab)] <- ''
    if (any(nzchar(lab))) tree$node.label <- lab
  }

  if (!is.null(len) && len[[root]] != 0) tree$root.edge <- len[[root]]

  attr(tree, 'class') <- 'phylo'
  attr(tree, 'order') <- 'cladewise'
  tree
}
