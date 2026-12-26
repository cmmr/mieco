# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' mieco Results
#'
#' Every result that mieco returns has the class `mieco`, in front of the
#' class of what it is (a `matrix`, a `dist`, a `data.frame`, or none for a
#' list or a vector), and one attribute for mieco's own use, `.mieco`.
#' Everything else about a result is ordinary R: its values, its dimnames,
#' and the attributes that hold its other results (such as an ordination's
#' `eig`).
#'
#' `.mieco` is a plain named list. `print()` never shows it.
#'
#' * `fn`: the name of the mieco function that made the result.
#' * `kind`: what the result is, most specific first, such as
#'   `c("permanova", "test")` or `c("deseq2", "da", "features")`; see
#'   [mieco_kinds]. `is_mieco(x, "test")` tests for one.
#' * `title`: the title that `plot()` and `print()` give the result, unless
#'   `main` is given. It is the method's name, then " of " and the title of
#'   the result it was computed from, when that has one, such as
#'   `"Principal Coordinates Analysis of Bray-Curtis Dissimilarity"`.
#'   Every result has a title. Where the function gives none of its own,
#'   the title is the method's name (such as `"SIMPER"` or
#'   `"Rarefied Counts"`), and `auto_title` holds the same string: `plot()`
#'   and `print()` then give each plot or table a more specific title of
#'   their own (`"Volcano plot of DESeq2"`), and the results made from it
#'   don't take it into theirs. A title set by hand is always used.
#' * `auto_title`: the default title, as above, when `title` is one.
#' * `plots`: the plots that can draw the result, as the suffixes of
#'   mieco's `plot_*()` functions, the default first:
#'   `c("volcano", "ma", "rank")` means [plot_volcano()], [plot_ma()] and
#'   [plot_rank()]. See [plot.mieco()].
#' * `norm`: the normalizations and transformations that mieco applied to
#'   the counts behind the result, in order, such as `c("rarefy", "clr")`.
#'   mieco reads it to refuse a second transformation that would distort
#'   the data (see [mieco_norm]).
#' * `history`: the mieco functions that built the result, in order, each
#'   with the arguments that were given a value other than the default.
#'   Tables, trees, metadata and other large objects are not kept, only
#'   their argument names (see **History** below). [methods_text()] writes
#'   a methods paragraph from it.
#' * Other values that only `plot()` reads, such as `clust` on a distance
#'   matrix made with `clust`.
#'
#' @section History:
#' Each step of `history` is a list:
#'
#' * `fn`: the function's name.
#' * `args`: the arguments given a value other than the default, when the
#'   value is small: `NULL`, a formula (kept as a string), or a vector of
#'   up to eight values.
#' * `omitted`: the names of the other arguments that were given
#'   (count tables, metadata, trees, one value per sample).
#' * `inputs`: for each further argument that was itself a mieco result
#'   (the second matrix of [mantel()], the ordination of [envfit()]), that
#'   result's history. For a function that takes several tables as a list
#'   ([rpca_joint()], [diablo()]), named by table: each table's history,
#'   when it has one.
#' * `tables`: for such a function, the tables' names.
#' * `levels`: for [alpha_clme()], the levels of the ordered variable in
#'   the order tested: a list of one character vector, named by the
#'   variable.
#' * `split`: for a function run with `split` (see [mieco_split]), the
#'   column (`by`), the number of levels and of those tested (`n_levels`,
#'   `n_tested`), what the p-values were adjusted over (`adjust`) and how
#'   (`p_adjust`); for the result of one level, `by` and its `level`.
#'
#' The steps of the first argument that is a mieco result come first, so a
#' PCoA of Bray-Curtis distances of rarefied counts has three steps:
#' `rarefy`, `bray`, `pcoa`. The record follows a result only while mieco
#' makes it: passing it through another package usually gives a plain
#' object, and what is made from that starts a new history. An rbiom
#' object given as `counts` carries the record of its count table: the
#' `.mieco` attribute of `biom$counts`, which `rbiom::rarefy()` keeps from
#' [rarefy()], so a result made from it continues that history. So does a
#' moxi object ([read_moxi()]) in which a matrix's `values` were replaced
#' with a mieco result.
#'
#' @section Arithmetic and subsetting:
#' Arithmetic on a distance matrix, such as `sqrt(d)` or `1 - d`, gives new
#' values, so the result loses its title and its `method` attribute (the
#' metric's ID), and plots as "Distances"; it keeps `clust` and `order`.
#' Arithmetic on other results gives plain values.
#'
#' Rows of a data frame result taken with `[` are still the result, with
#' its `.mieco`. Anything else taken with `[` (columns of a data frame,
#' part of a matrix, a distance matrix or a vector) is a plain object,
#' without the class or the attribute. To title a result
#' yourself, set `attr(x, ".mieco")$title`, or give `plot()` a `main`.
#'
#' @param x  Any object.
#' @param kind  `NULL`, or a kind (see [mieco_kinds]): then `is_mieco()`
#'        also requires `x` to be of that kind.
#'
#' @return `is_mieco()`: `TRUE` or `FALSE`.
#'
#' @name mieco
#' @aliases .mieco mieco_display
#' @examples
#'     d   <- bray(iris[, 1:4])
#'     ord <- pcoa(d)
#'     ord
#'     class(ord)
#'     str(attr(ord, '.mieco'))
#'
#'     is_mieco(ord)
#'     is_mieco(ord, 'ord')
#'
#'     # Arithmetic drops the title.
#'     attr(sqrt(d), '.mieco')$title
#'
#'     # Your own title.
#'     attr(ord, '.mieco')$title <- 'Iris flowers'
#'     plot(ord, 'Species', iris)
NULL



#------------------------------------------------------------------------------
# Reading and writing `.mieco`.
#------------------------------------------------------------------------------

# The `.mieco` list of `x`, or an empty list.
mieco_info <- function (x) {
  info <- attr(x, '.mieco', exact = TRUE)
  if (is.list(info)) info else list()
}


# The `.mieco` record that an argument `x` carries into a step, for its
# history and its `norm` (mieco_begin()): its attribute; or, for an rbiom
# object, the attribute of its count table (`x$counts`), where rbiom keeps
# the record of the mieco steps that made the table (rbiom::rarefy() runs
# mieco::rarefy()); or, for a moxi object, the attribute of the matrix that
# mieco's functions use. NULL without one. (An rbiom or moxi object is not a
# mieco result: mieco_info() and the plots don't read this.)
mieco_attr <- function (x) {
  info <- attr(x, '.mieco', exact = TRUE)
  if (is.null(info) && inherits(x, 'rbiom'))
    info <- tryCatch(attr(x$counts, '.mieco', exact = TRUE), error = function (e) NULL)
  if (is.null(info) && inherits(x, 'moxi'))
    info <- tryCatch(attr(x$matrices[[moxi_matrix_name(x)]]$values, '.mieco', exact = TRUE), error = function (e) NULL)
  info
}


# One value of the `.mieco` list of `x`, or NULL.
get_mieco <- function (x, name) {
  mieco_info(x)[[name]]
}


# `x` with the values in `...` set in its `.mieco` list (a NULL value
# removes one). The list is kept last among the attributes, and dropped
# when empty.
set_mieco <- function (x, ...) {
  info <- mieco_info(x)
  new  <- list(...)
  # A title given replaces the default one.
  if ('title' %in% names(new) && !'auto_title' %in% names(new)) info$auto_title <- NULL
  for (nm in names(new)) {
    if (is.null(new[[nm]])) info[[nm]] <- NULL
    else                    info[[nm]] <- new[[nm]]
  }
  attr(x, '.mieco') <- NULL
  if (length(info)) attr(x, '.mieco') <- info
  x
}


# The kinds of `x`, most specific first (character(0) when it has none).
mieco_kind <- function (x) {
  kind <- get_mieco(x, 'kind')
  if (is.character(kind)) kind else character(0)
}


#' @rdname mieco
#' @export
is_mieco <- function (x, kind = NULL) {
  if (is.null(kind)) return (inherits(x, 'mieco'))
  any(kind %in% mieco_kind(x))
}


#------------------------------------------------------------------------------
# read_moxi()'s object has the class "mieco" so that it prints as a summary,
# but it is data for the functions, not a result of one: it has no kind, no
# history, and none of a result's tables or plots. The functions that read
# a result say so, where they would report a damaged result.
#------------------------------------------------------------------------------
stop_if_data <- function (x, arg = 'x') {
  if (inherits(x, 'moxi'))
    stop_input(
      '`', arg, '` is a moxi object: the data that read_moxi() read, not a result, so it has no ',
      'tables, plots or methods text of its own. Give it to a function as its ',
      'counts, or take what it holds from its `matrices`, `axes`, `trees` and `hierarchies`.', arg = arg )
  invisible(NULL)
}


# The title of `x`: a single non-empty string, or NULL. A default title
# (`auto_title`, the method's name, given to a result that its function
# didn't title) is NULL here, so that plots and the results made from `x`
# give their own, more specific titles; a title set by hand is used.
mieco_title <- function (x) {
  title <- get_mieco(x, 'title')
  if (identical(title, get_mieco(x, 'auto_title'))) return (NULL)
  if (is.character(title) && length(title) == 1 && !is.na(title) && nzchar(title)) title
}


# The default title of a result made by `fn` (see mieco_stamp()): its name
# in RESULT_TITLES, else in the registries of methods; NULL when neither
# has one.
default_title <- function (fn) {
  if (!is.character(fn) || length(fn) != 1L || is.na(fn)) return (NULL)
  if (!is.null(RESULT_TITLES[[fn]])) return (RESULT_TITLES[[fn]])
  reg <- tryCatch(methods_registry(), error = function (e) NULL)
  if (!is.null(reg) && fn %in% rownames(reg)) return (reg[fn, 'name'])
  NULL
}


# The titles of the results of functions that aren't methods of a
# registry (whose results are titled with the method's name).
RESULT_TITLES <- list(
  rarefy = 'Rarefied Counts', qmp_rarefy = 'Absolute Abundances (QMP)',
  qmp_scale = 'Absolute Abundances (QMP)', alr = 'Additive Log Ratios',
  ilr = 'Isometric Log Ratios', philr = 'PhILR Balances', count_rollup = 'Summed Counts',
  filter_features = 'Filtered Counts',
  normalize = 'Normalized Counts', replace_zeros = 'Counts with Zeros Replaced',
  batch_correct = 'Batch-Corrected Counts',
  log_ratio = 'Log Ratio', balance = 'Balance', variation_array = 'Variation Array',
  zero_pattern = 'Zero Patterns', core_features = 'Core Features', core_abundance = 'Core Abundance',
  abundance_classes = 'Abundance Classes', core_occupancy = 'Abundance-Occupancy Core',
  shared_features = 'Shared Features',
  alpha_div_rarefied = 'Rarefied Alpha Diversity', beta_div_rarefied = 'Rarefied Dissimilarity',
  rarefaction_curve = 'Rarefaction Curves', hill_extrapolation = 'Interpolated and Extrapolated Hill Numbers',
  hill_standardize = 'Standardized Hill Numbers', species_accumulation = 'Species Accumulation',
  species_pool = 'Species Pool Estimates', species_pool_accumulation = 'Species Pool Accumulation',
  beta_partition = 'Beta Diversity Partition', beta_partition_multi = 'Multiple-Site Beta Diversity Partition',
  nodf = 'Nestedness (NODF)', weighted_nodf = 'Nestedness (WNODF)', nodf_test = 'Nestedness Test',
  niche_breadth = 'Niche Breadth', niche_breadth_test = 'Generalists and Specialists',
  neutral_model = 'Neutral Community Model', valencia = 'VALENCIA Community State Types',
  mpd_ses = 'Net Relatedness Index (SES of MPD)', mntd_ses = 'Nearest Taxon Index (SES of MNTD)',
  beta_nti = 'Beta Nearest Taxon Index', raup_crick_bray = 'Raup-Crick (Bray-Curtis)',
  raup_crick_null = 'Raup-Crick Null Distances', assembly_processes = 'Community Assembly Processes',
  stochasticity_ratio = 'Stochasticity Ratios',
  icamp = 'Community Assembly by Phylogenetic Bin (iCAMP)',
  assoc_network = 'Association Network', assoc_pairs = 'Associated Pairs',
  assoc_network_compare = 'Comparison of Association Networks',
  assoc_network_diff = 'Differential Associations', assoc_network_robustness = 'Robustness',
  assoc_network_vulnerability = 'Vulnerability', assoc_cohesion = 'Cohesion',
  assoc_rmt = 'RMT Threshold', assoc_network_random = 'Random Networks',
  cross_assoc = 'Cross-Table Associations', halla = 'HAllA Blocks', envfit = 'Fitted Variables', ord_biplot = 'Biplot Arrows',
  procrustes = 'Procrustes Analysis', procrustes_test = 'Procrustes Test (PROTEST)',
  coinertia = 'Co-inertia Analysis',
  rpca_joint = 'Joint Robust Aitchison PCA', ctf = 'Compositional Tensor Factorization',
  bioenv = 'BIO-ENV', forward_select = 'Forward Selection', backward_select = 'Backward Elimination', varpart = 'Variation Partitioning',
  varpart_hierarchical = 'Hierarchical Partitioning',
  vif = 'Variance Inflation Factors', ord_surface = 'Smooth Surface',
  pairwise_letters = 'Compact Letter Display',
  mantel_correlogram = 'Mantel Correlogram', mantel_regression = 'Multiple Regression on Distance Matrices',
  distance_decay = 'Distance Decay',
  phylo_signal = 'Phylogenetic Signal in Niche Preferences',
  moran_i = "Moran's I", dbmem = 'Moran\'s Eigenvector Maps (dbMEM)',
  principal_response_curves = 'Principal Response Curves', simper = 'SIMPER',
  titan = 'Threshold Indicator Taxa Analysis (TITAN)',
  alpha_power = 'Power of Alpha Diversity Tests', composition_power = 'Power to Compare Compositions',
  permanova_power = 'PERMANOVA Power',
  ancombc_global = 'ANCOM-BC Global Test', ancombc_pairwise = 'ANCOM-BC Pairwise Tests',
  ancombc_dunnett = 'ANCOM-BC Dunnett Tests', ancombc_trend = 'ANCOM-BC Trend Test',
  da_sensitivity = 'Differential Abundance Sensitivity', decontam = 'Contaminants (decontam)',
  decontam_not = 'Non-Contaminants (decontam)', sourcetracker = 'Source Tracking (SourceTracker)',
  feast = 'Source Tracking (FEAST)',
  conqur_tune = 'ConQuR Tuning', dmm = 'Dirichlet-Multinomial Mixtures', enterotype = 'Enterotypes',
  random_forest = 'Random Forest', coda_lasso = 'Compositional Lasso',
  coda_lasso_pairwise = 'Pairwise Log-Ratio Lasso', elastic_net = 'Elastic Net',
  splsda_tune = 'sPLS-DA Tuning',
  diablo = 'DIABLO', diablo_tune = 'DIABLO Tuning',
  first_differences = 'First Differences', first_distances = 'First Distances',
  volatility = 'Volatility', feature_volatility = 'Feature Volatility', nmit = 'NMIT Distances',
  geo_dist = 'Geographic Distance', dysbiosis_score = 'Dysbiosis Score' )


# The title for plot(): the title of `x`, or else `fallback`.
plot_title <- function (x, fallback = NULL) {
  title <- mieco_title(x)
  if (is.null(title)) fallback else title
}


# The title of a result made by `what` (a display name) from an input
# titled `from` (a string, or NULL): "<what> of <from>", or `what` alone.
title_of <- function (what, from = NULL) {
  if (is.character(from) && length(from) == 1 && !is.na(from) && nzchar(from) && !is.null(what))
    paste(what, 'of', from)
  else what
}


# `x` without its `mieco` class and `.mieco` attribute: the matrix, dist,
# data frame, list or vector underneath, with its other attributes.
mieco_plain <- function (x) {
  attr(x, '.mieco') <- NULL
  cls <- setdiff(oldClass(x), 'mieco')
  # A matrix's implicit class is not kept as an attribute.
  if (is.matrix(x) && !length(setdiff(cls, c('matrix', 'array')))) cls <- NULL
  oldClass(x) <- if (length(cls)) cls else NULL
  x
}



#------------------------------------------------------------------------------
# Making a result.
#------------------------------------------------------------------------------

# `x` as a mieco result.
#
#   kind   Its kinds, most specific first: c('permanova', 'test').
#   title  Its title (see ?mieco), or NULL.
#   plots  The plot_*() functions that draw it (their suffixes), default
#          first. NULL takes them from MIECO_PLOTS by `kind`.
#   norm   What this function did to the counts, as mieco_norm() names it
#          ('rarefy', 'clr', ...), added to what the input recorded.
#   ...    Other values for the `.mieco` list (such as `clust`).
#   base   The classes after 'mieco'. By default those `x` has (without
#          any 'mieco'), or else c('matrix', 'array') for a matrix; none
#          for a list or vector.
#   step   The calling function's record (mieco_begin()).
#
# The class becomes c('mieco', base), and `.mieco` is set last among the
# attributes: list(fn, kind, title, plots, norm, history, ...).
new_mieco <- function (
    x, kind, title = NULL, plots = NULL, norm = NULL, ..., base = NULL,
    step = mieco_step() ) {

  if (is.null(base)) {
    base <- as.character(setdiff(oldClass(x), 'mieco'))
    base <- base[!startsWith(base, 'mieco_')]
    # (A data frame or dist has its class already.)
    if (!length(base) && is.matrix(x)) base <- c('matrix', 'array')
  }
  oldClass(x) <- c('mieco', base)

  # What set_mieco() already put on `x` (a title, `clust`) is kept; a
  # default title is made again.
  old <- mieco_info(x)
  if (identical(old$title, old$auto_title)) old$title <- NULL
  old <- old[setdiff(names(old), c('fn', 'kind', 'plots', 'norm', 'history', 'auto_title', names(list(...))))]
  if (is.null(title)) title <- old$title
  old$title <- NULL

  info <- mieco_stamp(kind, title = title, plots = plots, norm = norm, ..., step = step)
  attr(x, '.mieco') <- NULL
  attr(x, '.mieco') <- c(info, old)
  x
}


# `x` as a result of kinds `kind`, unless it already has kinds: for values
# that C code returns with the class set.
mieco_ensure <- function (x, kind, base = NULL) {
  if (length(mieco_kind(x))) x else new_mieco(x, kind, base = base)
}


# The `.mieco` list of a result of kinds `kind`, made by the exported
# function now running (see new_mieco()): for structure(x, class = 'mieco',
# .mieco = mieco_stamp(kind)).
mieco_stamp <- function (kind, title = NULL, plots = NULL, norm = NULL, ..., step = mieco_step()) {
  if (is.null(plots)) plots <- plots_of(kind)
  norm <- c(step$norm, norm)
  fn   <- if (is.null(step$fn)) kind[[1]] else step$fn
  more <- list(...)

  # A result that its function didn't title gets a default title, the
  # method's name, kept in `auto_title` too (see mieco_title()).
  auto <- NULL
  if (is.null(title)) {
    auto  <- if (!is.null(more$auto_title)) more$auto_title else if (!is.null(step$fn)) default_title(fn)
    title <- auto
  }
  more$auto_title <- NULL

  info <- c(
    list(
      fn      = fn,
      kind    = kind,
      title   = title,
      plots   = if (length(plots)) plots,
      norm    = if (length(norm)) norm,
      history = step_history(step) ),
    more,
    list(auto_title = auto) )
  info[!vapply(info, is.null, logical(1))]
}


# A count table that mieco transformed: `x` with `.mieco` holding `fn`,
# `norm` and `history`. A base matrix also gets the class
# c('mieco', 'matrix', 'array'), so that print() leaves `.mieco` out;
# sparse and other tables keep their class.
mieco_table <- function (x, norm, step = mieco_step()) {
  x     <- object_rows(x, step)
  title <- default_title(step$fn)
  info <- list(
    fn      = step$fn,
    kind    = 'table',
    title   = title,
    norm    = c(step$norm, norm),
    history = step_history(step),
    auto_title = title )
  info <- info[!vapply(info, is.null, logical(1))]
  if (is.matrix(x) && !isS4(x) && is.null(oldClass(x)))
    oldClass(x) <- c('mieco', 'matrix', 'array')
  attr(x, '.mieco') <- info
  x
}



#------------------------------------------------------------------------------
# History.
#------------------------------------------------------------------------------

# Arguments that say how to compute, not what: never recorded.
STEP_SKIP <- c('cpus', 'warn', 'verbose', 'progress')

# The longest vector kept as an argument's value.
STEP_MAX_LEN <- 8L


# Records the call of the exported function `fn`, for the results it makes:
# the first line of every exported function that returns a result. Sets
# `.mieco_step` in the caller's frame, which new_mieco() finds:
#
#   fn       The function's name.
#   args     The arguments given a value other than the default, when the
#            value is small (see step_value()).
#   omitted  The names of the other arguments given.
#   inputs   The histories of the arguments that are mieco results, after
#            the first.
#   tables   The names of the tables of a list (mieco_step_tables()).
#   prior    The history of the first argument that is a mieco result.
#   norm     Its `norm`.
#
# It forces the arguments that were given, as the function would anyway.
mieco_begin <- function (fn) {

  env  <- parent.frame()
  fun  <- sys.function(sys.parent())
  fmls <- formals(fun)

  step    <- list(fn = fn)
  args    <- list()
  omitted <- character(0)
  inputs  <- list()
  prior   <- NULL
  norm    <- NULL
  first   <- TRUE

  # Named arguments in `...`, which the function passes on to a method
  # (da_sensitivity()'s `groups`), are recorded as its own are; unnamed
  # ones only when they are mieco results (inputs).
  dots <- list()
  if ('...' %in% names(fmls))
    dots <- tryCatch(eval(quote(list(...)), env), error = function (e) list())
  dot_names <- names(dots)
  if (is.null(dot_names)) dot_names <- rep('', length(dots))
  for (i in seq_along(dots))
    if (!nzchar(dot_names[[i]])) {
      info <- mieco_attr(dots[[i]])
      if (is.list(info) && length(info$history)) inputs[[paste0('..', i)]] <- info$history
    }
  dots <- dots[nzchar(dot_names) & !dot_names %in% c(names(fmls), STEP_SKIP)]

  for (nm in c(setdiff(names(fmls), c('...', STEP_SKIP)), names(dots))) {

    is_dot <- nm %in% names(dots) && !nm %in% names(fmls)
    if (!is_dot && eval(call('missing', as.name(nm)), env)) next
    val <- if (is_dot) dots[[nm]]
           else tryCatch(get(nm, envir = env, inherits = FALSE), error = function (e) STEP_SKIP)
    if (identical(val, STEP_SKIP)) next

    info <- mieco_attr(val)
    if (is.list(info)) {
      # A result with several levels, for a function that reads one.
      if ('split' %in% info$kind && !fn %in% SPLIT_READERS) stop_split_input(val, nm)
      if (first) {
        prior <- info$history
        norm  <- info$norm
        first <- FALSE
      }
      else if (length(info$history)) inputs[[nm]] <- info$history
      next
    }

    kept <- step_value(val)
    if (is.null(kept) && !is.null(val)) {
      omitted <- c(omitted, nm)
      next
    }
    if (!is_dot && step_is_default(kept, fmls[[nm]], env)) next
    args[nm] <- list(kept)
  }

  for (nm in intersect(names(fmls), COUNT_ARGS)) if (!eval(call('missing', as.name(nm)), env))
    check_count(fn, nm, tryCatch(get(nm, envir = env, inherits = FALSE), error = function (e) NULL))

  if (length(args))    step$args    <- args
  if (length(omitted)) step$omitted <- omitted
  if (length(inputs))  step$inputs  <- inputs

  # `data` not given, with an rbiom (phyloseq, ...) object as `counts` and
  # an argument naming a column of its metadata: that metadata
  # (data_from_counts()). Not recorded: the object carries it.
  if (all(c('data', 'counts') %in% names(fmls))) data_from_counts(env, fn)

  # Sample metadata with its samples as row names: rbiom's, whose samples
  # are a column `.sample`, or an object's (sample_data()).
  if ('data' %in% names(fmls) && !eval(quote(missing(data)), env)) {
    d <- tryCatch(get('data', envir = env, inherits = FALSE), error = function (e) NULL)
    if (inherits(d, c('data.frame', 'rbiom', 'phyloseq', 'SummarizedExperiment', 'moxi')))
      assign('data', sample_data(d), envir = env)
  }

  # Whether `counts` is an object (rbiom, phyloseq, SummarizedExperiment, moxi):
  # a table made from it has its samples in rows (mieco_table()).
  object <- 'counts' %in% names(fmls) && !eval(quote(missing(counts)), env) &&
    inherits(tryCatch(get('counts', envir = env, inherits = FALSE), error = function (e) NULL),
             c('rbiom', 'phyloseq', 'SummarizedExperiment', 'moxi'))

  assign('.mieco_step', list(fn = fn, step = step, prior = prior, norm = norm, object = object), envir = env)
  invisible()
}


# Records argument `name` of the exported function now running as `value`
# in its history step, in place of what mieco_begin() recorded: for an
# argument that the function itself puts in a form history can keep (such
# as varpart()'s sets, a list); among the omitted arguments when `value` is
# NULL. The arguments named in `drop` are forgotten (sets in `...` that
# `name` now holds).
mieco_step_record <- function (name, value, drop = character(0)) {
  env <- mieco_step_env()
  if (is.null(env)) return (invisible())  # nocov: called from exported functions only
  rec  <- get('.mieco_step', envir = env, inherits = FALSE)
  st   <- rec$step
  args <- st$args[setdiff(names(st$args), c(name, drop))]
  omit <- setdiff(st$omitted, c(name, drop))
  if (is.null(value)) omit <- c(omit, name)
  else                args[name] <- list(value)
  rec$step <- c(
    list(fn = st$fn),
    if (length(args))      list(args = args),
    if (length(omit))      list(omitted = omit),
    if (length(st$inputs)) list(inputs = st$inputs),
    st[names(st) %in% c('tables', 'levels')] )
  assign('.mieco_step', rec, envir = env)
  invisible()
}


# Records the tables of the list `tabs`, the argument of the exported
# function now running (rpca_joint(), diablo()), in its history step: their
# names (`tables`; `prefix` and a number for a list without), and the
# history of each that mieco made (`inputs`, named by table). A list that
# the function will refuse is not recorded.
mieco_step_tables <- function (tabs, prefix) {
  env <- mieco_step_env()
  if (is.null(env) || !is.list(tabs) || is.object(tabs) || !length(tabs)) return (invisible())
  nms <- names(tabs)
  if (is.null(nms)) nms <- paste0(prefix, seq_along(tabs))
  if (anyNA(nms) || !all(nzchar(nms)) || anyDuplicated(nms)) return (invisible())
  past <- stats::setNames(lapply(tabs, function (x) mieco_attr(x)$history), nms)
  past <- past[lengths(past) > 0L]
  rec  <- get('.mieco_step', envir = env, inherits = FALSE)
  st   <- rec$step
  rec$step <- c(
    st[setdiff(names(st), 'inputs')],
    if (length(st$inputs) || length(past)) list(inputs = c(st$inputs, past)),
    list(tables = nms) )
  assign('.mieco_step', rec, envir = env)
  invisible()
}


# Records the levels `lev` of the ordered variable `name`, in the order
# tested, in the history step of the exported function now running
# (alpha_clme()).
mieco_step_levels <- function (name, lev) {
  env <- mieco_step_env()
  if (is.null(env)) return (invisible())
  rec <- get('.mieco_step', envir = env, inherits = FALSE)
  rec$step$levels <- stats::setNames(list(lev), name)
  assign('.mieco_step', rec, envir = env)
  invisible()
}


# An argument's value as history keeps it, or NULL when it is too large to
# keep: NULL itself, a formula (as a string), or a vector of up to
# STEP_MAX_LEN values (a factor as its labels), without attributes but
# names.
step_value <- function (val) {
  if (is.null(val)) return (NULL)
  if (inherits(val, 'formula'))
    return (paste(trimws(deparse(val, width.cutoff = 500L)), collapse = ' '))
  if (is.factor(val)) val <- as.character(val)
  if (!is.atomic(val) || !is.null(dim(val)) || length(val) > STEP_MAX_LEN) return (NULL)
  if (is.character(val) && any(nchar(val, 'bytes') > 200L, na.rm = TRUE)) return (NULL)
  nms <- names(val)
  val <- as.vector(val)
  names(val) <- nms
  val
}


# Whether `val` is what the default `default` (an argument's expression in
# the function's formals) gives in `env`: the same value, or the first of
# a vector of choices.
step_is_default <- function (val, default, env) {
  if (missing(default) || identical(default, quote(expr = ))) return (FALSE)
  dv <- tryCatch(eval(default, env), error = function (e) STEP_SKIP)
  if (identical(dv, STEP_SKIP)) return (FALSE)
  if (identical(val, dv)) return (TRUE)
  # NULL means "auto" where "auto" is the default.
  if (is.null(val) && identical(dv, 'auto')) return (TRUE)
  if (is.numeric(val) && is.numeric(dv) && length(val) == length(dv) &&
      isTRUE(all(val == dv)) && identical(names(val), names(dv))) return (TRUE)
  is.character(dv) && length(dv) > 1 && length(val) == 1 && identical(val, dv[[1]])
}


# The record of the exported function now running: `.mieco_step` in the
# nearest calling frame that has one, or an empty list.
mieco_step <- function () {
  for (i in rev(seq_len(sys.nframe()))) {
    env <- sys.frame(i)
    if (exists('.mieco_step', envir = env, inherits = FALSE))
      return (get('.mieco_step', envir = env, inherits = FALSE))
  }
  list()
}


# The frame of the exported function now running (the one mieco_begin()
# set up), or NULL.
mieco_step_env <- function () {
  for (i in rev(seq_len(sys.nframe()))) {
    env <- sys.frame(i)
    if (exists('.mieco_step', envir = env, inherits = FALSE)) return (env)
  }
  NULL
}


# A table made from an object (rbiom, phyloseq, SummarizedExperiment, moxi;
# `step$object`) has its samples in rows, mieco's default orientation,
# however the object stores them: `x`, made with the samples on the
# function's `margin`, is transposed when that is 2, its other attributes
# kept. A table given as such keeps its orientation.
object_rows <- function (x, step = mieco_step()) {
  force(x)  # made first: it may set the function's `margin` (philr())
  if (!isTRUE(step$object)) return (x)
  env <- mieco_step_env()
  m   <- if (!is.null(env)) tryCatch(get('margin', envir = env, inherits = FALSE), error = function (e) NULL)
  if (!identical(as.integer(m), 2L)) return (x)
  table_t(x)
}


# `x` transposed, of the same class (base, Matrix or slam), with its other
# attributes (but `.mieco`, which the caller sets) kept.
table_t <- function (x) {
  att <- attributes(x)
  keep <- att[setdiff(names(att), c('dim', 'dimnames', 'class', 'names', '.mieco',
                                    'Dim', 'Dimnames', 'i', 'j', 'p', 'x', 'v', 'nrow', 'ncol', 'factors', 'uplo', 'diag'))]
  out <- switch(
    get_matrix_package(x),
    base   = { cl <- oldClass(x); y <- t(unclass(x)); if (!is.null(cl)) oldClass(y) <- cl; y },
    slam   = { y <- x; y$i <- x$j; y$j <- x$i; y$nrow <- x$ncol; y$ncol <- x$nrow
               y$dimnames <- if (!is.null(x$dimnames)) rev(x$dimnames); y },
    Matrix = Matrix::t(x) )
  for (nm in names(keep)) attr(out, nm) <- keep[[nm]]
  out
}


# Makes the mieco result `x` the first input of the exported function now
# running, when mieco_begin() could not see it among the arguments (the
# distance matrix on the left of `dm ~ terms`): results made there continue
# its history and inherit its `norm`.
mieco_adopt <- function (x) {
  info <- attr(x, '.mieco', exact = TRUE)
  if (!is.list(info)) return (invisible())
  for (i in rev(seq_len(sys.nframe()))) {
    env <- sys.frame(i)
    if (!exists('.mieco_step', envir = env, inherits = FALSE)) next
    step <- get('.mieco_step', envir = env, inherits = FALSE)
    if (is.null(step$prior) && is.null(step$norm)) {
      step$prior <- info$history
      step$norm  <- info$norm
      assign('.mieco_step', step, envir = env)
    }
    break
  }
  invisible()
}


# The history of a result made in the function that `step` records.
step_history <- function (step) {
  if (is.null(step$step)) return (step$prior)
  c(step$prior, list(step$step))
}



#------------------------------------------------------------------------------
# Dispatch by kind: the function <generic>_mieco_<kind> of the first of the
# kinds of `x` that has one, or NULL.
#------------------------------------------------------------------------------
mieco_method <- function (generic, x) {
  ns <- topenv()
  for (k in mieco_kind(x)) {
    f <- get0(paste0(generic, '_mieco_', k), envir = ns, mode = 'function', inherits = FALSE)
    if (!is.null(f)) return (f)
  }
  NULL
}



#' @rdname print_mieco
#' @export
print.mieco <- function (x, ...) {
  f <- mieco_method('print', x)
  # (Those three print more than the table, or its header.)
  if (is_mieco(x, 'split') && is.list(attr(x, 'split', exact = TRUE)) && !any(mieco_kind(x) %in% c('alpha_test', 'ord', 'test')))
                             print_table_result(x, ...)
  else if (!is.null(f))      f(x, ...)
  else if (inherits(x, 'moxi')) cat(moxi_lines(x, ...), sep = '\n')  # read_moxi()'s
  else if (is.data.frame(x)) print_table_result(x, ...)
  else                       print(mieco_plain(x), ...)
  invisible(x)
}


#' @export
format.mieco <- function (x, ...) {
  f <- if (!is_mieco(x, 'split')) mieco_method('format', x)
  if (!is.null(f)) return (f(x, ...))
  format(mieco_plain(x), ...)
}


# Arithmetic. Each kind says what is left of the result with a function
# after_math_mieco_<kind>(res); without one, the values are plain.
#' @export
Ops.mieco <- function (e1, e2) {
  x   <- if (is_mieco(e1)) e1 else e2
  res <- NextMethod()
  f   <- mieco_method('after_math', x)
  if (is.null(f)) mieco_plain(res) else f(res)
}

#' @export
Math.mieco <- function (x, ...) {
  res <- NextMethod()
  f   <- mieco_method('after_math', x)
  if (is.null(f)) mieco_plain(res) else f(res)
}


# A subset that lost `.mieco` (columns of a data frame; part of a matrix or
# vector) is no longer a result: it is returned plain.
#' @export
`[.mieco` <- function (x, ...) {
  res <- NextMethod()
  if (inherits(res, 'mieco') && !is.list(attr(res, '.mieco', exact = TRUE))) res <- mieco_plain(res)
  res
}



#' @export
as.matrix.mieco <- function (x, ...) {
  f <- mieco_method('as_matrix', x)
  if (!is.null(f)) return (f(x, ...))
  as.matrix(mieco_plain(x), ...)
}


#' Predict from a mieco Model
#'
#' Predictions from a model fitted by [random_forest()], [coda_lasso()],
#' [coda_lasso_pairwise()], [elastic_net()], [splsda()] or [diablo()]. Each model's page
#' describes its arguments and what it returns.
#'
#' @param object  A fitted model (see [mieco_kinds]).
#' @param ...  The model's arguments, such as `newdata`.
#'
#' @return The predictions, as the model's page describes.
#'
#' @export
predict.mieco <- function (object, ...) {
  stop_if_data(object, 'object')
  if (is_mieco(object, 'split')) stop_split_input(object, 'object')
  f <- mieco_method('predict', object)
  if (is.null(f))
    stop_input(
      'This result is not a model: predict() is for results of ',
      'random_forest(), coda_lasso(), elastic_net(), splsda() and diablo().', arg = 'object' )
  f(object, ...)
}


# The values of an arithmetic result alone: its names, or its dim and
# dimnames, and no other attribute.
math_plain <- function (res) {
  keep <- attributes(res)[c('names', 'dim', 'dimnames')]
  attributes(res) <- keep[!vapply(keep, is.null, logical(1))]
  res
}
