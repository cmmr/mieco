# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Objects of class "moxi", as read_moxi() and the moxi R package
# (github.com/cmmr/moxi, folder r) return them: what mieco's functions take
# from one (moxi_part()), and how one prints. Their structure is described in
# that package's r/R/moxi-package.R. The choice of a matrix follows r/R/access.R
# there, the tree r/R/tree.R (but numbered as read_tree() does it), and
# print.moxi() r/R/print.R.



#------------------------------------------------------------------------------
# What mieco's functions take from the "moxi" object `x`, wherever they take an
# rbiom, phyloseq or SummarizedExperiment object:
#
#   'counts'    The matrix, as the object stores it.
#   'margin'    Where its samples are: 1 (rows) or 2 (columns).
#   'data'      The sample metadata, a data frame with the samples of the
#               matrix as row names, or NULL.
#   'taxonomy'  A character matrix with the features of the matrix as row
#               names and a column per rank, or NULL.
#   'tree'      A phylo object, or NULL.
#
# The matrix is the one that moxi's specification says (D17.4): the default that
# the object names, else its first. `arg` is the argument that `x` was
# given as.
#------------------------------------------------------------------------------
moxi_part <- function (x, what, arg = 'counts') {

  name <- moxi_matrix_name(x, arg)
  m    <- x$matrices[[name]]
  axes <- c(m$row_axis, m$col_axis)
  is_s <- axes %in% names(x$axes)[1L]  # (The sample axis is the first.)
  if (sum(is_s) != 1L)
    stop_input(
      '`', arg, '`: the matrix "', name, '" is a table of "', axes[[1L]], '" by "', axes[[2L]],
      '". It must have the samples on one side, and only on one. ',
      'Name another matrix with read_moxi(matrix = ).', arg = arg )

  margin <- if (is_s[[1L]]) 1L else 2L
  if (what == 'margin') return (margin)
  if (what == 'counts') return (moxi_counts(x, m))

  if (what == 'data')
    return (moxi_data(x, m, margin, name, arg))

  axis <- axes[[3L - margin]]
  if (what == 'tree') {
    t <- moxi_pick(x$trees, axis, 'phylogeny', 'tree')
    return (if (!is.null(t)) moxi_phylo(t, row.names(x$axes[[axis]]$fields)))
  }

  h <- moxi_pick(x$hierarchies, axis, 'taxonomy', 'classification')
  if (is.null(h)) return (NULL)
  fields <- x$axes[[axis]]$fields
  if (!all(h$levels %in% names(fields)))
    stop_input('`', arg, '`: the features have no field for the rank ',
               name_list(setdiff(h$levels, names(fields))), '.', arg = arg)
  ids <- moxi_ids(x, m)[[3L - margin]]
  tax <- do.call(cbind, lapply(h$levels, function (f) as.character(fields[[f]])))
  tax <- tax[moxi_rows(ids, fields, arg), , drop = FALSE]
  dimnames(tax) <- list(ids, h$levels)
  tax
}


# The name of the matrix that mieco's functions use.
moxi_matrix_name <- function (x, arg = 'counts') {

  names <- names(x$matrices)
  if (!length(names)) stop_input('`', arg, '` is a moxi object without matrices.', arg = arg)
  name  <- x$attributes[['default']]
  if (is.null(name)) return (names[[1L]])
  if (!name %in% names)
    stop_input(
      '`', arg, '` is a moxi object whose default matrix, "', name, '", is not in it. ',
      'It has: ', paste0('"', names, '"', collapse = ', '), '.', arg = arg )
  name
}


# The row and column names of `m`, an element of `x$matrices`. A side without
# names has every entry of its axis, in order.
moxi_ids <- function (x, m) {
  v   <- m$values
  ids <- if (isS4(v)) v@Dimnames else dimnames(v)
  if (is.null(ids)) ids <- list(NULL, NULL)
  if (is.null(ids[[1L]])) ids[[1L]] <- row.names(x$axes[[m$row_axis]]$fields)
  if (is.null(ids[[2L]])) ids[[2L]] <- row.names(x$axes[[m$col_axis]]$fields)
  ids
}


# The cells of `m`, with names, in a class that the C code reads.
moxi_counts <- function (x, m) {

  v <- moxi_known(m$values, m$implicit)
  if (inherits(v, 'lgCMatrix')) {
    need_package('Matrix', 'read_moxi')
    v <- Matrix::sparseMatrix(
      i = v@i, p = v@p, x = as.double(v@x), dims = v@Dim, dimnames = v@Dimnames, index1 = FALSE )
  }
  else if (is.logical(v)) storage.mode(v) <- 'integer'

  if (isS4(v)) {
    if (any(vapply(v@Dimnames, is.null, NA))) v@Dimnames <- moxi_ids(x, m)
  }
  else if (is.null(rownames(v)) || is.null(colnames(v))) dimnames(v) <- moxi_ids(x, m)
  v
}


# `v`, a sparse matrix whose cells without an entry are missing, as an ordinary one with
# NA there; anything else as it is. moxi's package makes such matrices, and says so in
# the element `implicit` beside one (here `implicit`) or its attribute `moxi_implicit`.
moxi_known <- function (v, implicit = NULL) {
  if (!identical(implicit %||% attr(v, 'moxi_implicit', exact = TRUE), 'missing') || !isS4(v)) return (v)
  # (Of compressed columns, compressed rows or triplets: slots are attributes.)
  slot <- function (name) attr(v, name, exact = TRUE)
  of_p <- function () rep(seq_along(v@p[-1L]) - 1L, diff(v@p))
  at   <- cbind(slot('i') %||% of_p(), slot('j') %||% of_p()) + 1L
  x    <- slot('x') %||% rep(TRUE, nrow(at))
  out  <- array(x[0L][1L], v@Dim, if (!all(vapply(v@Dimnames, is.null, NA))) v@Dimnames)
  out[at] <- x
  if (inherits(v, 'symmetricMatrix')) out[at[, 2:1, drop = FALSE]] <- x
  out
}


# The metadata of the samples of `m`, the matrix named `name`: those of the
# sample axis, then those that belong to the matrix only.
moxi_data <- function (x, m, margin, name, arg) {

  ids    <- moxi_ids(x, m)[[margin]]
  shared <- x$axes[[if (margin == 1L) m$row_axis else m$col_axis]]$fields
  own    <- if (margin == 1L) m$row_fields else m$col_fields
  if (!length(shared) && !length(own)) return (NULL)

  # Subsetting also drops a column's `moxi_type`.
  take <- function (fields, rows) lapply(unclass(fields), function (v) moxi_value(v, x$axes)[rows])
  cols <- take(shared, moxi_rows(ids, shared, arg))
  if (length(own)) {
    own   <- take(own, moxi_rows(ids, own, arg))
    taken <- moxi_lower(names(own)) %in% moxi_lower(names(cols))
    names(own)[taken] <- paste(name, names(own)[taken], sep = '.')
    cols  <- c(cols, own)
  }
  # A name that is there already gets _1, _2, ...
  nm <- names(cols)
  for (k in which(duplicated(nm))) {
    j <- 1L
    while (paste0(nm[k], '_', j) %in% names(cols)) j <- j + 1L
    names(cols)[k] <- paste0(nm[k], '_', j)
  }

  structure(cols, row.names = ids, class = 'data.frame')
}


# Names as the format compares them: the case of the letters A to Z, in any locale, tells no two apart.
moxi_lower <- function (x) chartr(paste(LETTERS, collapse = ''), paste(letters, collapse = ''), x)


# The rows of the data frame `fields` for the samples or features `ids`: by
# row name, or in order for one without row names of its own.
moxi_rows <- function (ids, fields, arg) {
  rows <- match(ids, row.names(fields))
  if (!anyNA(rows)) return (rows)
  if (is.integer(.row_names_info(fields, 0L)) && nrow(fields) == length(ids)) return (seq_along(ids))
  stop_input('`', arg, '`: the moxi object has no metadata for ', name_list(ids[is.na(rows)]), '.', arg = arg)
}


# The tree or classification (`what`) in `records` for the entries of an
# axis: the one with the usual name, else the first, else NULL.
moxi_pick <- function (records, axis, name, what) {

  records <- records[vapply(records, `[[`, '', 'axis') == axis]
  if (length(records) <= 1L) return (if (length(records)) records[[1L]])

  names <- names(records)
  usual <- match(name, moxi_lower(names))
  if (!is.na(usual)) return (records[[usual]])
  warning(
    'The features have ', length(names), ' ', what, 's and none is named "', name,
    '", so the first was used: ', name_list(names[1L]), ', not ', name_list(names[-1L]), '.', call. = FALSE )
  records[[1L]]
}


# A column of metadata, where numbers of entries of an axis (the format's type
# "ref", such as each sample's control) become the entries' names.
moxi_value <- function (v, axes) {
  if (is.list(v)) return (lapply(v, moxi_value, axes))
  axis <- attr(v, 'moxi_ref', exact = TRUE)
  if (is.null(axis)) return (v)
  row.names(axes[[axis]]$fields)[as.vector(v)]
}


#------------------------------------------------------------------------------
# A stored tree as a phylo object, numbered as read_tree() numbers its trees:
# the edges in preorder, the tips 1..K and the internal nodes K + 1.. in the
# order of their edges. The file has only each node's parent, and not an
# order of siblings: they come in the order of their first tips among `ids`,
# the names of the axis's entries.
#
# `t`: an element of a "moxi" object's `trees`. In `t$parent`, nodes 1..n are
# the n entries of the axis, NA for one that isn't in the tree; the internal
# nodes follow, each after its children, the root last.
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


#------------------------------------------------------------------------------
# A "moxi" object given where a tree is wanted stands for the tree of its
# features: the one moxi_part() picks. Anything else is returned as it is,
# for the function's own checks.
#------------------------------------------------------------------------------
moxi_tree <- function (tree, arg = 'tree') {
  if (!inherits(tree, 'moxi')) return (tree)
  out <- moxi_part(tree, 'tree', arg = arg)
  if (is.null(out))
    stop_input('`', arg, '`: the moxi object has no tree of its features to use.', arg = arg)
  out
}


# What the cells of `m`, an element of `x$matrices`, are: "bool", "integer",
# "float32" or "float64". `type` says it where their R type doesn't.
moxi_kind <- function (m) {
  if (!is.null(m$type)) return (m$type)
  type <- typeof(if (isS4(m$values)) m$values@x else m$values)
  switch(type, logical = 'bool', double = 'float64', type)
}


# The columns of the history that the format knows; any other is a user's own.
MOXI_HISTORY <- c('time', 'tool', 'version', 'action', 'parameters', 'environment', 'citations', 'inputs', 'duration')


#------------------------------------------------------------------------------
# A summary of what the object holds, for print.mieco(): read_moxi()'s result
# is a "mieco" object too, after "moxi", so that it prints this way when the
# moxi package, whose print.moxi() shows the same, isn't loaded. It is a tree of
# lines, as the program's `moxi info` has it: each axis with its trees and
# classifications below it.
#------------------------------------------------------------------------------
moxi_lines <- function (x, width = getOption('width'), ...) {

  dims <- function (v) if (isS4(v)) v@Dim else dim(v)
  num  <- function (n) format(n, big.mark = ',', scientific = FALSE, trim = TRUE)
  utf8 <- isTRUE(l10n_info()[['UTF-8']])
  box  <- if (utf8) c(branch = '\u251c\u2500\u2500 ', last = '\u2514\u2500\u2500 ', passing = '\u2502   ', times = '\u00d7')
          else      c(branch = '|-- ', last = '`-- ', passing = '|   ', times = 'x')

  # `items`: of each its text, and then the texts below it.
  tree <- function (items) {
    last <- seq_along(items) == length(items)
    unlist(Map(items, last, USE.NAMES = FALSE, f = function (item, last) {
      below <- item[-1L]
      c(paste0(box[[if (last) 'last' else 'branch']], item[[1L]]),
        if (length(below)) paste0(if (last) '    ' else box[['passing']], rep(box[c('branch', 'last')], c(length(below) - 1L, 1L)), below))
    }))
  }
  # One for each of `parts`: f(part, name).
  each    <- function (parts, f) lapply(seq_along(parts), function (i) f(parts[[i]], names(parts)[[i]]))
  section <- function (title, items) if (length(items)) c('', title, tree(items))

  a     <- x$attributes
  shown <- a[!names(a) %in% c('derived_from', 'file_writer', 'file_written')]
  value <- function (v) {
    v <- if (inherits(v, 'POSIXct')) format(v, '%Y-%m-%d %H:%M:%S', tz = 'UTC', usetz = TRUE) else trimws(format(as.vector(v)))
    paste(gsub('[[:space:]]+', ' ', v), collapse = '; ')
  }
  on <- function (parts, axis) parts[vapply(parts, function (p) identical(p$axis, axis), NA)]

  lines <- c(
    '<moxi>',
    if (length(shown)) tree(each(shown, function (v, key) paste0('@', key, ' ', value(v)))),

    section('axes', each(x$axes, function (a, name) c(
      paste0(name, ' <n = ', num(nrow(a$fields)), ', ', num(length(a$fields)), if (length(a$fields) == 1L) ' field>' else ' fields>'),
      unlist(each(on(x$trees, name),       function (t, name) paste0(name, ' <tree: ', if (t$rooted) 'rooted' else 'unrooted', '>'))),
      unlist(each(on(x$hierarchies, name), function (h, name) paste0(name, ' <hierarchy: ', paste(h$levels, collapse = ', '), '>'))) ))),

    section('matrices', each(x$matrices, function (m, name) paste0(
      name, ' <', moxi_kind(m), ': ', num(dims(m$values)[[1L]]), ' ', m$row_axis, ' ', box[['times']], ' ', num(dims(m$values)[[2L]]), ' ', m$col_axis,
      if (isTRUE(m$symmetric)) ', symmetric',
      if (length(x$matrices) > 1L && identical(name, a[['default']])) ', default', '>' ))),

    # (Its columns are shown when one of them is the user's own.)
    if (length(x$history)) c(
      '', paste0('history <table: ', num(nrow(x$history)), if (nrow(x$history) == 1L) ' step>' else ' steps>'),
      if (!all(names(x$history) %in% MOXI_HISTORY)) tree(as.list(names(x$history))) ))

  long <- nchar(lines, 'width') > width
  lines[long] <- paste0(strtrim(lines[long], max(width - 3L, 1L)), '...')
  lines
}


# What a BIOM table that is made of the object `x` has no place for, beside what the core sees for
# itself in the parts that it is given: phrases for its note, in the words of mi_biom_leaves()
# (src/core/moxi_derive.c).
moxi_leaves <- function (x) {
  name <- moxi_matrix_name(x)
  m    <- x$matrices[[name]]
  used <- c(m$row_axis, m$col_axis)
  own  <- x$hierarchies[vapply(x$hierarchies, function (h) identical(h$axis, setdiff(used, names(x$axes)[[1L]])), NA)]
  own  <- c(intersect('taxonomy', names(own)), names(own))[seq_len(min(1L, length(own)))]
  rest <- names(x$hierarchies)
  rest <- rest[-match(own, rest, nomatch = length(rest) + 1L)]
  keys <- names(x$attributes)
  mine <- startsWith(as.character(keys), 'mieco:')
  keys <- keys[!mine & !startsWith(as.character(keys), 'file_') & !keys %in% c('derived_from', 'default')]
  of   <- m$attributes[!(names(m$attributes) == 'value_type' & vapply(m$attributes, identical, NA, 'count'))]
  named <- function (info) unlist(lapply(unname(info), function (f) names(f$attributes)))
  keys <- unique(c(keys, unlist(lapply(unname(x$axes[used]), function (a) c(names(a$attributes), named(a$field_info)))), named(m$row_field_info), named(m$col_field_info), names(of)))
  listed <- function (v, one, several) if (length(v)) paste(if (length(v) == 1L) one else several, paste0("'", v, "'", collapse = ', '))
  c(listed(setdiff(names(x$matrices), name),  'the matrix', 'the matrices'),
    listed(names(x$trees),                    'the tree', 'the trees'),
    listed(setdiff(names(x$axes), used),      'the table', 'the tables'),
    listed(rest,                              'the classification', 'the classifications'),
    listed(keys,                              'the attribute', 'the attributes'),
    if (any(mine)) 'the result of mieco\'s',
    if (length(x$history)) 'the history')
}
