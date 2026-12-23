# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Print mieco's Results
#'
#' A mieco result prints as what it is. Tables, ordinations and distance
#' matrices print a preview, in the manner of the tibble package, rather
#' than every value: a header saying what the object is (a data frame,
#' matrix or `dist`) and how big, and its title; the first rows, with each
#' column's type under its name; as many columns as fit the console; and a
#' footer counting the rows and columns left out and naming the object's
#' other attributes. Tests and models print a summary, and vectors and
#' other matrices print as themselves. The `.mieco` attribute (see
#' [mieco]) is never shown. The object itself is unchanged:
#' `as.data.frame(x)`, `as.matrix(x)` or `unclass(x)` print it in full.
#'
#' @param x  A mieco result.
#'
#' @param ...  Arguments for the result's printout. For the previews:
#'
#'   * `n`: the number of rows to print (samples, for a distance matrix).
#'     `NULL`, the default, prints every row of up to 20, and the first 10
#'     of more; `Inf` prints them all.
#'   * `width`: the width of the output, in characters: columns that don't
#'     fit are left out and named in the footer. Default
#'     `getOption("width")`.
#'   * `digits`: the significant digits of each number. Default `3`.
#'
#'   For a test, `digits`. A community-types result (see [mieco_types])
#'   prints its types and how their number was chosen before its first
#'   samples.
#'
#' @return `x`, invisibly.
#'
#' @name print_mieco
#' @examples
#'     # An ordination: the first rows of its coordinates.
#'     ord <- pcoa(bray(iris[, 1:4]))
#'     ord
#'     print(ord, n = 3, digits = 2)
#'
#'     # A distance matrix: the top-left corner of its lower triangle.
#'     bray(iris[, 1:4])
#'
#'     # A test: a summary.
#'     permanova(bray(iris[, 1:4]), ~ Species, iris, permutations = 99)
#'
#'     # The values as a plain matrix.
#'     head(unclass(ord))
NULL



# The rows of `total` to print, by `n` (see ?print_mieco).
print_n_rows <- function (total, n) {
  if (is.null(n)) return (if (total <= 20) total else min(total, 10))
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 0)
    stop_input('`n` must be a non-negative number, or Inf.', arg = 'n')
  as.integer(min(total, n))
}


# The output width, from `width`.
print_width <- function (width) {
  if (is.null(width)) width <- getOption('width', 80L)
  if (!is.numeric(width) || length(width) != 1 || is.na(width) || width < 10)
    stop_input('`width` must be a number of at least 10.', arg = 'width')
  as.integer(width)
}


# The multiplication sign and ellipsis, where the console can show them.
print_sym <- function (utf8 = isTRUE(l10n_info()[['UTF-8']])) {
  if (utf8) list(times = '\u00d7', more = '\u2026')
  else list(times = 'x', more = '...')
}


# A column's type, abbreviated as tibble does: "dbl", "int", "chr", ...
print_type <- function (v) {
  if (is.ordered(v))   return ('ord')
  if (is.factor(v))    return ('fct')
  if (inherits(v, 'Date')) return ('date')
  if (is.matrix(v) || is.data.frame(v)) return ('mat')
  switch(
    typeof(v),
    double    = 'dbl',
    integer   = 'int',
    character = 'chr',
    logical   = 'lgl',
    complex   = 'cpl',
    list      = 'list',
    class(v)[[1]] )
}


# Strings no wider than `w`, cut with an ellipsis (one character wide in
# UTF-8, "..." otherwise).
print_cut <- function (s, w = 40L) {
  long <- !is.na(s) & nchar(s, type = 'width') > w
  if (any(long)) {
    more <- print_sym()$more
    s[long] <- paste0(substr(s[long], 1L, w - nchar(more, type = 'width')), more)
  }
  s
}


# The cells of column `v`, as strings, and whether to right-align them.
# Numbers have `digits` significant digits each, lined up on the decimal
# point unless any is in scientific notation. Cells where `blank` is TRUE
# are empty, and don't count towards the alignment.
print_cells <- function (v, digits, blank = NULL) {

  if (any(blank)) {
    cl <- print_cells(v[!blank], digits)
    s  <- rep('', length(v))
    s[!blank] <- cl$s
    return (list(s = s, right = cl$right))
  }

  if (is.matrix(v) || is.data.frame(v)) {
    k <- NCOL(v)
    return (list(s = rep(sprintf('<%s [%d]>', print_type(v), k), NROW(v)), right = FALSE))
  }

  if (is.list(v)) {
    s <- vapply(v, function (z) sprintf('<%s [%d]>', class(z)[[1]], length(z)), '')
    return (list(s = s, right = FALSE))
  }

  if (is.numeric(v) && !is.factor(v)) {
    s <- if (is.double(v)) as.character(signif(v, digits)) else as.character(v)
    s[is.na(s)] <- 'NA'
    if (is.double(v) && !any(grepl('e', s, fixed = TRUE))) {
      dot <- regexpr('.', s, fixed = TRUE)
      int <- ifelse(dot > 0, substr(s, 1L, dot - 1L), s)
      dec <- ifelse(dot > 0, substring(s, dot), '')
      s   <- paste0(
        formatC(int, width = max(0L, nchar(int))),
        formatC(dec, width = -max(0L, nchar(dec))) )
    }
    return (list(s = s, right = TRUE))
  }

  if (is.logical(v)) {
    s <- as.character(v)
    s[is.na(s)] <- 'NA'
    return (list(s = s, right = TRUE))
  }

  s <- as.character(v)
  s[is.na(s)] <- 'NA'
  list(s = print_cut(s), right = FALSE)
}


# Pads strings to width `w`, on the left (`right`) or the right.
print_pad <- function (s, w, right) {
  gap <- pmax(0L, w - nchar(s, type = 'width'))
  pad <- strrep(' ', gap)
  if (right) paste0(pad, s) else paste0(s, pad)
}


# The lines that print the data frame `df` (a plain one): `head`, lines
# that go after "# " at the top; a column-name row, a type row (`types`),
# and the first rows (by `n`), with as many columns as fit `width`; then
# the rows and columns left out, and `attrs`, the names of the object's
# other attributes. `rows` names the rows ("rows", "samples", ...);
# `extra_rows` more were left out before `df` was made. `blank`, a logical
# matrix the shape of `df`, marks cells to leave empty.
print_table_lines <- function (
    df, head, n = NULL, width = NULL, digits = 3L, attrs = NULL,
    types = TRUE, rows = 'rows', extra_rows = 0L, blank = NULL, below = NULL ) {

  sym   <- print_sym()
  width <- print_width(width)
  nr    <- nrow(df)
  nc    <- length(df)
  k     <- print_n_rows(nr, n)
  sub   <- df[seq_len(k), , drop = FALSE]

  # Row labels: the row names, or else the row numbers.
  named <- .row_names_info(df) > 0L
  rl    <- if (named) print_cut(rownames(sub), 30L) else as.character(seq_len(k))
  rw    <- max(0L, nchar(rl, type = 'width'))

  # The columns that fit, each as wide as its name, type and cells.
  cols <- list()
  used <- rw
  for (j in seq_len(nc)) {
    cl  <- print_cells(sub[[j]], digits, if (!is.null(blank)) blank[seq_len(k), j])
    nm  <- names(df)[[j]]
    z   <- if (!is.null(below[[nm]])) which(sub[[j]] == 0)
    if (length(z)) cl$s[z] <- paste0('<', vapply(below[[nm]][z], format, '', digits = digits))
    ty  <- if (types) paste0('<', print_type(df[[j]]), '>') else ''
    w   <- max(nchar(c(nm, ty, cl$s), type = 'width'))
    if (length(cols) && used + 1L + w > width) break
    cols[[length(cols) + 1L]] <- list(name = nm, type = ty, s = cl$s, right = cl$right, w = w)
    used <- used + 1L + w
  }

  head <- head[!is.na(head) & nzchar(head)]
  out  <- paste('#', head)
  if (length(cols)) {
    row_line <- function (lab, cells) paste0(
      print_pad(lab, rw, !named), ' ',
      paste(cells, collapse = ' ') )
    out <- c(out, row_line('', vapply(cols, function (cc) print_pad(cc$name, cc$w, cc$right), '')))
    if (types)
      out <- c(out, row_line('', vapply(cols, function (cc) print_pad(cc$type, cc$w, cc$right), '')))
    for (i in seq_len(k))
      out <- c(out, row_line(rl[[i]], vapply(cols, function (cc) print_pad(cc$s[[i]], cc$w, cc$right), '')))
  }
  out <- sub(' +$', '', out)

  # What was left out.
  more <- nr - k + extra_rows
  if (more > 0)
    out <- c(out, sprintf('# %s %d more %s', sym$more, more, if (more == 1) sub('s$', '', rows) else rows))
  left <- setdiff(seq_len(nc), seq_along(cols))
  if (length(left)) {
    what <- vapply(utils::head(left, 20L), function (j) {
      nm <- names(df)[[j]]
      if (types) sprintf('%s <%s>', nm, print_type(df[[j]])) else nm
    }, '')
    if (length(left) > 20L) what <- c(what, sprintf('and\001%d\001more', length(left) - 20L))
    out <- c(out, print_wrap(sprintf(
      '%s %d more column%s: %s', sym$more, length(left),
      if (length(left) == 1) '' else 's', paste(what, collapse = ', ') ), width))
  }
  if (more > 0)
    out <- c(out, sprintf('# Use print(x, n = ...) to see more %s', rows))
  if (length(attrs))
    out <- c(out, print_wrap(paste('Attributes:', paste(attrs, collapse = ', ')), width))
  out
}


# A footer line, wrapped to `width` after "# ", without parting a column's
# name from its type.
print_wrap <- function (s, width) {
  s <- gsub(' <', '\001<', s, fixed = TRUE)
  gsub('\001', ' ', strwrap(s, width = width - 1L, exdent = 2L, prefix = '# '), fixed = TRUE)
}


# The names of the attributes of `x` besides `skip` (and `display`).
print_attrs <- function (x, skip) {
  setdiff(names(attributes(x)), c(skip, '.mieco'))
}



#------------------------------------------------------------------------------
# Data frames.
#------------------------------------------------------------------------------

# What a data frame result is, for its header: its title (?mieco_display),
# or else the name its plot() gives it.
print_df_label <- function (x) {

  # Its header line counts the core, under its title.
  if (is_mieco(x, 'core_features')) return (core_features_label(x))
  if (is_mieco(x, 'abundance_classes')) return (abundance_classes_label(x))
  if (is_mieco(x, 'core_occupancy')) return (core_occupancy_label(x))
  if (is_mieco(x, 'shared_features')) return (shared_features_label(x))
  if (is_mieco(x, 'network_vulnerability')) return (network_vulnerability_label(x))
  if (is_mieco(x, 'network_robustness')) return (network_robustness_label(x))
  if (is_mieco(x, 'assoc_rmt')) return (assoc_rmt_label(x))
  if (is_mieco(x, 'network_random')) return (network_random_label(x))
  if (is_mieco(x, 'cohesion')) return (cohesion_label(x))
  if (is_mieco(x, 'power')) return (power_label(x))

  title <- mieco_title(x)
  if (!is.null(title)) return (title)

  cls <- c(mieco_kind(x), '')[[1]]
  if (startsWith(cls, 'ancombc')) {
    # Subsetting rows with `[` drops the `method` attribute.
    if (is.null(attr(x, 'method', exact = TRUE))) return (NULL)
    nm   <- ancombc_plot_name(x)
    test <- sub('^ancombc_?', '', cls)
    return (switch(
      test,
      global   = paste(nm, 'global test'),
      pairwise = paste(nm, 'pairwise tests'),
      dunnett  = paste(nm, "Dunnett's tests"),
      trend    = paste(nm, 'trend test'),
      nm ))
  }

  switch(
    cls,
    ancom = {
      g <- attr(x, 'groups', exact = TRUE)
      if (is.character(g) && length(g)) paste('ANCOM:', paste(g, collapse = ' vs ')) else 'ANCOM'
    },
    dirmult_ttest = 'Dirichlet-multinomial t-test',
    da_wilcoxon   = ,
    da_ttest      = ,
    da_lm         = ,
    dirmult_lm    = ,
    deseq2        = ,
    edger         = ,
    edger_lrt     = ,
    edger_exact   = ,
    limma         = ,
    limma_voom    = ,
    metagenomeseq = ,
    metagenomeseq_zig = ,
    corncob       = ,
    rademu        = ,
    fastancom     = ,
    linda         = ,
    maaslin2      = ,
    maaslin3      = {
      # Subsetting rows with `[` drops the `method` attribute.
      m <- attr(x, 'method', exact = TRUE)
      if (is.null(m)) NULL else da_method_name(m)
    },
    lefse = {
      g <- attr(x, 'groups', exact = TRUE)
      if (is.character(g) && length(g)) paste('LEfSe:', paste(g, collapse = ' vs ')) else 'LEfSe'
    },
    da_sensitivity = {
      m <- attr(x, 'method', exact = TRUE)
      if (is.null(m)) NULL else paste('Sensitivity of', da_method_name(m))
    },
    assoc_pairs   = assoc_pairs_label(x),
    cross_assoc   = cross_assoc_label(x),
    network_diff  = 'Differential Associations',
    simper        = 'SIMPER',
    indicator_species = indsp_label(x),
    rarefaction_curve = 'Rarefaction curves',
    species_accumulation      = 'Species accumulation',
    species_pool              = 'Species pool estimates',
    species_pool_accumulation = 'Accumulated species pool estimates',
    neutral_model = neutral_model_label(x),
    niche_breadth      = niche_breadth_label(x),
    niche_breadth_test = niche_breadth_test_label(x),
    mpd_ses       = 'Net Relatedness Index (NRI)',
    mntd_ses      = 'Nearest Taxon Index (NTI)',
    first_differences = 'First Differences',
    first_distances   = 'First Distances',
    mantel_correlogram = 'Mantel correlogram',
    phylo_signal  = 'Phylogenetic signal (Mantel correlogram)',
    bioenv        = if (isTRUE(attr(x, 'partial', exact = TRUE))) 'BIO-ENV (partial)' else 'BIO-ENV',
    decontam      = ,
    decontam_not  = {
      # Subsetting rows with `[` drops the `test` attribute.
      t <- attr(x, 'test', exact = TRUE)
      nm <- if (cls == 'decontam') 'decontam' else 'decontam_not'
      if (is.null(t)) nm else sprintf('%s (%s)', nm, t)
    },
    NULL )
}


# The print() method of every data frame result.
print_table_result <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  # A split result (R/split.r): how it was split, and notes under the table.
  parts <- if (is_mieco(x, 'split')) split_info(x)
  df <- if (is.null(parts)) x else print_split_tables(x)
  class(df) <- 'data.frame'
  sym  <- print_sym()
  head <- c(
    sprintf('A data.frame: %d %s %d', nrow(df), sym$times, length(df)),
    print_df_label(x), print_split_label(parts) )
  cat(
    print_table_lines(
      df, head, n = n, width = width, digits = digits,
      attrs = print_attrs(x, c('names', 'row.names', 'class')) ),
    sep = '\n' )
  if (!is.null(parts)) print_split_notes(x, width)
  invisible(x)
}

print_mieco_ancom            <- print_table_result
print_mieco_assoc_pairs      <- print_table_result
print_mieco_cross_assoc      <- print_table_result
print_mieco_network_diff     <- print_table_result
print_mieco_network_robustness    <- print_table_result
print_mieco_network_vulnerability <- print_table_result
print_mieco_assoc_rmt        <- print_table_result
print_mieco_network_random   <- print_table_result
print_mieco_cohesion         <- print_table_result
print_mieco_ancombc          <- print_table_result
print_mieco_ancombc_global   <- print_table_result
print_mieco_ancombc_pairwise <- print_table_result
print_mieco_ancombc_dunnett  <- print_table_result
print_mieco_ancombc_trend    <- print_table_result
print_mieco_dirmult_ttest    <- print_table_result
print_mieco_dirmult_lm       <- print_table_result
print_mieco_da_wilcoxon      <- print_table_result
print_mieco_da_ttest         <- print_table_result
print_mieco_da_lm            <- print_table_result
print_mieco_lefse            <- print_table_result
print_mieco_indicator_species <- print_table_result
print_mieco_fastancom        <- print_table_result
print_mieco_linda            <- print_table_result
print_mieco_deseq2           <- print_table_result
print_mieco_edger            <- print_table_result
print_mieco_edger_lrt        <- print_table_result
print_mieco_edger_exact      <- print_table_result
print_mieco_limma            <- print_table_result
print_mieco_limma_voom       <- print_table_result
print_mieco_metagenomeseq    <- print_table_result
print_mieco_metagenomeseq_zig <- print_table_result
print_mieco_corncob          <- print_table_result
print_mieco_rademu           <- print_table_result
print_mieco_maaslin2         <- print_table_result
print_mieco_maaslin3         <- print_table_result
print_mieco_da_sensitivity   <- print_table_result
print_mieco_simper           <- print_table_result
print_mieco_bioenv           <- print_table_result
print_mieco_envfit           <- print_table_result
print_mieco_decontam         <- print_table_result
print_mieco_core_features    <- print_table_result
print_mieco_shared_features  <- print_table_result
print_mieco_decontam_not     <- print_table_result
print_mieco_rarefaction_curve <- print_table_result
print_mieco_species_accumulation      <- print_table_result
print_mieco_species_pool              <- print_table_result
print_mieco_species_pool_accumulation <- print_table_result
print_mieco_neutral_model   <- print_table_result
print_mieco_niche_breadth   <- print_table_result
print_mieco_niche_breadth_test <- print_table_result
print_mieco_mpd_ses         <- print_table_result
print_mieco_mntd_ses        <- print_table_result
print_mieco_assembly        <- print_table_result
print_mieco_first_differences <- print_table_result
print_mieco_first_distances <- print_table_result
print_mieco_mantel_correlogram <- print_table_result



#------------------------------------------------------------------------------
# Distance matrices: the top-left corner of the lower triangle.
#------------------------------------------------------------------------------

print_mieco_dist <- function (x, n = NULL, width = NULL, digits = 3L, ...) {

  size <- attr(x, 'Size', exact = TRUE)
  unit <- dist_plot_name(x)$unit
  how  <- dist_plot_order_name(dist_clust_of(x))
  head <- c(
    sprintf('A dist: %d %s (lower triangle)', size, if (size == 1) sub('s$', '', unit) else unit),
    mieco_title(x),
    if (!is.null(how)) paste0(toupper(substr(how, 1, 1)), substring(how, 2)) )

  # Rows 2 to k + 1 and columns 1 to k, as print.dist() shows the triangle,
  # with the upper triangle blank.
  k   <- if (size < 2) 0L else print_n_rows(size - 1L, n)
  lab <- attr(x, 'Labels', exact = TRUE)
  if (is.null(lab)) lab <- as.character(seq_len(size))
  df    <- data.frame()
  blank <- NULL
  if (k > 0) {
    idx   <- seq_len(k + 1L)
    m     <- as.matrix(x)[idx, idx, drop = FALSE][-1L, -(k + 1L), drop = FALSE]
    blank <- upper.tri(m)
    df    <- as.data.frame(unname(m), stringsAsFactors = FALSE)
    names(df)    <- lab[seq_len(k)]
    rownames(df) <- make.unique(lab[idx[-1L]])
  }

  cat(
    print_table_lines(
      df, head, n = Inf, width = width, digits = digits, types = FALSE,
      rows = unit, extra_rows = max(0L, size - 1L - k), blank = blank,
      attrs = print_attrs(x, c('Size', 'Labels', 'Diag', 'Upper', 'class', 'call')) ),
    sep = '\n' )
  invisible(x)
}

