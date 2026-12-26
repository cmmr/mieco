# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The probes (schema_probes.r) as commands of the `mieco` program: every
# object that a probe's call takes is written to a file, and every other
# argument becomes a flag. For test-cli.r of both tiers, which run the
# commands and compare their result files with what the calls return.

# Probes that say in R what a command says otherwise, or that take an object
# of R alone; the call here is the same analysis with arguments that both
# have.
CLI_PROBES <- list(
  ancombc_trend        = quote(ancombc_trend(fit, n_bootstraps = 10L, cpus = cpus)),
  mantel_regression    = quote(mantel_regression(dm, formula = ~ x + grp, data = meta, permutations = 9, cpus = cpus)),
  varpart              = quote(varpart(counts, sets = list(a = '~ grp', b = 'x'), data = meta, norm = 'hellinger', cpus = cpus)),
  varpart_hierarchical = quote(varpart_hierarchical(counts, sets = list(a = '~ grp', b = 'x'), data = meta, norm = 'hellinger', cpus = cpus)),
  balance              = quote(balance(counts, c('F1', 'F2'), c('F3', 'F4', 'F5'))),
  log_ratio            = quote(log_ratio(counts, c('F1', 'F2'), c('F3', 'F4', 'F5'))),
  plot_ternary         = quote(plot_ternary(counts, parts = c('F1', 'F2', 'F3'), groups = 'grp', data = meta)),
  count_rollup         = quote(count_rollup(counts, stats::setNames(rep(c('a', 'b', 'c'), 4), colnames(counts)), cpus = cpus)),
  alpha_gam            = quote(alpha_gam(adiv, ~ grp + s(x, k = 5), meta, term = 'grp', cpus = cpus)),
  bioenv               = quote(bioenv(dm, ~ x + day, meta, cpus = cpus)),
  geo_dist             = quote(geo_dist(cbind(lon = c(a = 0, b = 10, c = 20), lat = c(0, 5, 10)), cpus = cpus)),
  ord_surface          = quote(ord_surface(ord, 'F1', as.data.frame(counts), n_knots = 4L, n_grid = 11L, keep_gam = FALSE)),
  # (Its own centroids are data of the R package, which the program in C hasn't.)
  valencia             = quote(valencia(counts, centroids = mieco::valencia_centroids[, 1:12], cpus = cpus)) )


# schema_fixtures(), with names for the values per sample that it has none
# for: a file always has them, and a result keeps them.
cli_fixtures <- function () {
  fx <- schema_fixtures()
  fx$g12  <- stats::setNames(fx$g12, rownames(fx$xd))
  for (nm in c('conc', 'neg')) fx[[nm]] <- stats::setNames(fx[[nm]], rownames(fx$counts))
  fx
}


# The words of the command that the call `cl` of `fn` is, in the
# environment `env`; its files are written in `dir`. An argument that has no
# form on a command line is an error. Tables of counts are written with their
# samples on `side`, which --samples says unless it is the default.
cli_command <- function (fn, cl, env, dir, side = 'columns') {

  if (identical(cl[[1L]], quote(suppressWarnings))) cl <- cl[[2L]]
  cl   <- match.call(get(fn, asNamespace('mieco')), cl)
  args <- lapply(as.list(cl)[-1L], eval, envir = env)
  if (any(!nzchar(names(args)))) stop('unnamed arguments in `...`')
  sel   <- cli_selector(fn)
  specs <- cli_specs(fn, if (!is.null(sel)) args[[sel]])
  first <- if (length(args)) args[[1L]]
  ids   <- if (inherits(first, 'dist')) attr(first, 'Labels') else if (length(dim(first))) rownames(first) else names(first)

  sided   <- FALSE
  file_of <- function (v, name, spec) {
    path <- function (ext) file.path(dir, paste0(fn, '-', name, '.', ext))
    out  <- function (ext, text) { writeLines(enc2utf8(text), path(ext), sep = '', useBytes = TRUE); path(ext) }
    if (inherits(v, 'phylo')) return (out('nwk', cli_newick(v)))
    if (is_mieco(v))          { cli_result_write(v, list(fn = 'none'), path('moxi')); return (path('moxi')) }
    if (inherits(v, 'dist')) {
      if (is.null(attr(v, 'Labels'))) attr(v, 'Labels') <- ids %||% paste0('i', seq_len(attr(v, 'Size')))
      return (out('tsv', cli_table_text(cli_table(v, 'matrix'))))
    }
    if (is.atomic(v) && is.null(dim(v))) v <- data.frame(row.names = names(v) %||% ids, value = v, stringsAsFactors = FALSE)
    if (is.null(rownames(v))) rownames(v) <- ids[seq_len(nrow(v))] %||% paste0('i', seq_len(nrow(v)))
    if (is.null(colnames(v))) colnames(v) <- paste0('V', seq_len(ncol(v)))
    # (A table with text in it is metadata.)
    if (cli_sided(spec) && (is.matrix(v) || all(vapply(v, is.numeric, NA)))) {
      sided <<- TRUE
      # (as.matrix() drops the row numbers of a data frame without names.)
      if (side == 'columns') v <- t(`rownames<-`(as.matrix(v), rownames(v)))
    }
    out('tsv', cli_table_text(id_frame(v, 'id')))
  }
  text_of <- function (v) {
    if (inherits(v, 'formula')) return (paste(deparse(v, width.cutoff = 500L), collapse = ' '))
    if (is.numeric(v)) number_text(v) else if (is.logical(v)) tolower(v) else as.character(v)
  }

  words <- fn
  for (nm in names(args)) {
    v <- args[[nm]]
    if (is.null(v)) next
    if (nm == 'cpus') { words <- c(words, '--cpus', text_of(v)); next }
    s    <- specs[[nm]]
    form <- cli_file_form(c(s, list(name = nm)))
    several <- form == 'tables' || (form == 'path' && is.list(v) && !is.object(v))
    words <- c(words, paste0('--', nm), if (several)
      paste0(names(v), '=', mapply(file_of, v, paste0(nm, '-', names(v)), MoreArgs = list(spec = s)))
    else if (form == 'path') file_of(v, nm, s)
    else if (is.list(v) && !is.data.frame(v)) unlist(Map(function (k, e) paste0(k, '=', text_of(e)), names(v), v))
    else if (form == 'at' && (is.object(v) && !inherits(v, 'formula') || !is.null(dim(v)) || length(v) > 9L))
      paste0('@', file_of(v, nm, s))
    else text_of(v))
  }
  c(unname(words), if (sided && side == 'rows') c('--samples', side))
}


# Runs a command, with its messages caught: list(status, said, out), `said`
# the lines of its standard error and `out` those of its standard output.
cli_try <- function (...) {
  said <- textConnection(NULL, 'w', local = TRUE)
  sink(said, type = 'message')
  on.exit({ sink(type = 'message'); close(said) })
  out <- utils::capture.output(status <- mieco_cli(c(...)))
  list(status = status, said = textConnectionValue(said), out = out)
}


# A result with nothing that depends on how it was asked for: no `.mieco`
# history, and no environment of a formula.
cli_plain <- function (x) {
  if (is.language(x)) { attr(x, '.Environment') <- NULL; return (x) }
  a <- attributes(x)
  if (is.list(x)) {
    cl <- oldClass(x)
    x  <- unclass(x)
    for (i in seq_along(x)) if (!is.null(x[[i]])) x[[i]] <- cli_plain(x[[i]])
    oldClass(x) <- cl
  }
  for (n in setdiff(names(a), c('names', 'class', 'dim', 'dimnames', 'row.names', 'levels')))
    attr(x, n) <- if (n == '.mieco') a[[n]][c('fn', 'kind', 'title', 'plots', 'norm')] else cli_plain(a[[n]])
  x
}
