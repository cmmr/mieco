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
# the object names, else its only one. `arg` is the argument that `x` was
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
  if (is.null(name) && length(names) == 1L) return (names)

  have <- paste0('"', names, '"', collapse = ', ')
  if (is.null(name))
    stop_input(
      '`', arg, '` is a moxi object with ', length(names), ' matrices and no default. ',
      'Name the one to use with read_moxi(matrix = ): ', have, '.', arg = arg )
  if (!name %in% names)
    stop_input(
      '`', arg, '` is a moxi object whose default matrix, "', name, '", is not in it. ',
      'It has: ', have, '.', arg = arg )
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
    taken <- names(own) %in% names(cols)
    names(own)[taken] <- paste(name, names(own)[taken], sep = '.')
    cols  <- c(cols, own)
  }
  names(cols) <- make.unique(names(cols))

  structure(cols, row.names = ids, class = 'data.frame')
}


# The rows of the data frame `fields` for the samples or features `ids`: by
# row name, or in order for one without row names of its own.
moxi_rows <- function (ids, fields, arg) {
  rows <- match(ids, row.names(fields))
  if (!anyNA(rows)) return (rows)
  if (is.integer(.row_names_info(fields, 0L)) && nrow(fields) == length(ids)) return (seq_along(ids))
  stop_input('`', arg, '`: the moxi object has no metadata for ', name_list(ids[is.na(rows)]), '.', arg = arg)
}


# The tree or classification (`what`) in `records` for the entries of an
# axis: the one with the format's usual name, else the only one, else NULL.
moxi_pick <- function (records, axis, name, what) {

  records <- records[vapply(records, `[[`, '', 'axis') == axis]
  if (length(records) <= 1L) return (if (length(records)) records[[1L]])

  names <- names(records)
  if (name %in% names) return (records[[match(name, names)]])
  warning(
    'The features have ', length(names), ' ', what, 's and none is named "', name,
    '", so none was used: ', name_list(names), '.', call. = FALSE )
  NULL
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


# The structural keys among the attributes `a` of a file or an axis: names of columns,
# named `subject`, `time` and `batch`. NA: the attribute is there and says that there is none.
moxi_keys_of <- function (a) {
  keys <- lapply(list(subject = 'subject_key', time = 'time_key', batch = 'batch_key'), function (k) {
    v <- a[[k]]
    if (length(v) == 1L && (is.character(v) || (is.logical(v) && is.na(v)))) as.character(v)
  })
  unlist(keys)
}


# What the columns of moxi_part(x, 'data') are for, by their names: `subject`, `time` and `batch`,
# which the keys say, the samples' own or else the file's, when the samples have such a
# column and don't say themselves that they have no such key (NA); and `controls`,
# "samp_category" when it says that one is a negative control. NULL: none does. (An object that lacks what is needed: the function's to say.)
moxi_roles <- function (x) {
  data <- tryCatch(moxi_part(x, 'data'), mieco_input_error = function (e) NULL)
  if (is.null(data)) return (NULL)
  axis <- x$axes[[1L]]
  own  <- moxi_keys_of(axis$attributes)
  file <- moxi_keys_of(x$attributes)
  out  <- c(own, file[!names(file) %in% names(own)])
  out  <- c(out[out %in% names(axis$fields)], if (any(category_negative(data[['samp_category']]) %in% TRUE)) c(controls = 'samp_category'))
  if (length(out)) out
}

# MIxS's `samp_category` (MIXS:0001383) as which samples are negative controls: NA where
# that isn't known, and for what is neither one nor a sample. NULL for other values.
category_negative <- function (v) {
  if (!is.character(v) && !is.factor(v)) return (NULL)
  v <- as.character(v)
  if (all(is.na(v)) || !all(v %in% c('negative control', 'sample', 'positive control', 'PCR standard', 'Other', NA))) return (NULL)
  ifelse(v %in% c('negative control', 'sample'), v == 'negative control', NA)
}


#------------------------------------------------------------------------------
# A summary of what the object holds, for print.mieco(): read_moxi()'s result
# is a "mieco" object too, after "moxi", so that it prints this way when the
# moxi package, whose print.moxi() shows the same, isn't loaded.
#------------------------------------------------------------------------------
moxi_lines <- function (x, width = getOption('width'), ...) {

  dims <- function (v) if (isS4(v)) v@Dim else dim(v)
  num  <- function (n) format(n, big.mark = ',', scientific = FALSE, trim = TRUE)
  some <- function (n, one, many = paste0(one, 's')) paste(num(n), if (n == 1) one else many)
  pad  <- function (s) paste0(s, strrep(' ', max(nchar(s, 'width'), 0L) - nchar(s, 'width')))

  # A line for each of `parts`: its name, then f(part, name).
  section <- function (title, parts, f) {
    if (!length(parts)) return (NULL)
    text <- vapply(seq_along(parts), function (i) f(parts[[i]], names(parts)[[i]]), '')
    c(paste0(title, ':'), paste(paste0('  ', pad(names(parts))), text, sep = '  '))
  }

  a     <- x$attributes
  shown <- a[names(a) %in% c('title', 'identifier', 'description', 'file_written', 'file_writer')]
  keys  <- moxi_keys_of(a)
  rest  <- length(a) - length(shown) - length(keys)
  value <- function (v) {
    v <- if (inherits(v, 'POSIXct')) format(v, '%Y-%m-%d %H:%M:%S', tz = 'UTC', usetz = TRUE) else format(as.vector(v))
    paste(gsub('[[:space:]]+', ' ', v), collapse = '; ')
  }

  lines <- c(
    paste0('<moxi>, format version ', x$version),
    if (length(shown)) paste0(names(shown), ': ', vapply(shown, value, '')),
    if (any(!is.na(keys))) paste0('keys: ', paste(names(keys)[!is.na(keys)], '=', keys[!is.na(keys)], collapse = ', ')),
    if (rest > 0L) paste0('(', some(rest, 'more attribute'), ')'),

    section('axes', x$axes, function (a, name) paste0(
      if (name == names(x$axes)[[1L]]) some(nrow(a$fields), 'sample')
      else if (isTRUE(a$feature)) some(nrow(a$fields), 'feature')
      else some(nrow(a$fields), 'entry', 'entries'),
      ', ', some(length(a$fields), 'field') )),

    section('matrices', x$matrices, function (m, name) paste0(
      paste(num(dims(m$values)), collapse = ' x '), '  (', m$row_axis, ' x ', m$col_axis, ')',
      ', ', moxi_kind(m),
      if (isTRUE(m$symmetric)) ', symmetric',
      if (length(x$matrices) > 1L && identical(name, a[['default']])) ', default' )),

    section('trees', x$trees, function (t, name) paste0(
      'on ', t$axis, ', ', some(length(t$parent) - nrow(x$axes[[t$axis]]$fields), 'internal node'),
      if (!t$rooted) ', unrooted' )),

    section('hierarchies', x$hierarchies, function (h, name)
      paste0('on ', h$axis, ': ', paste(h$levels, collapse = ' > '))),

    if (length(x$history)) paste0('history: ', paste(names(x$history), collapse = ', ')) )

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
