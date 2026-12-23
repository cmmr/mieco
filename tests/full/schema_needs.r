# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# What the functions need of the data (FN_NEEDS, DATA_RULES, and the needs
# the registries give), against what they do: each method of each wrapper,
# and each function that atima's pages call, is run on small datasets that
# each fail one need (six groups for a test of two, a numeric variable for
# a test of groups, missing values, more features than samples,
# proportions, no tree, a group of one sample). mieco_resolve() is asked
# first, with mieco_data()'s summary of the same data. Shared by
# data-raw/schema_needs.r, which prints what disagrees, and
# tests/full/test-schema_needs.r, which fails on it.


# A tree of features `ids`, every branch of length 1.
needs_tree <- function (ids) {
  nwk <- ids[[1L]]
  for (id in ids[-1L]) nwk <- paste0('(', nwk, ':1,', id, ':1)')
  read_tree(paste0(nwk, ';'))
}


# The datasets: a base one, and each variant of it, as list(counts, meta,
# tree), and what each variant breaks.
NEEDS_VARIANTS <- c(
  base       = 'nothing',
  grp6       = '`grp` has six levels',
  grp_num    = '`grp` is numeric',
  grp_na     = '`grp` and `subj` have missing values',
  grp_one    = 'a level of `grp` has one sample',
  wide       = 'more features than samples',
  props      = 'proportions, not counts',
  no_tree    = 'no tree' )

needs_data <- function (variant = 'base') {

  set.seed(1)
  n <- 20L
  p <- if (variant == 'wide') 30L else 12L
  counts <- matrix(rpois(n * p, 30) + rep(c(0L, 10L), each = n / 2), n, p,
                   dimnames = list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', seq_len(p))))
  counts[cbind(seq_len(n), rep_len(c(1L, 5L, 9L), n))] <- 0L
  meta <- data.frame(
    row.names = rownames(counts),
    grp  = rep(c('a', 'b'), each = n / 2),
    x    = round(seq(1, 10, length.out = n) + sin(seq_len(n)), 2),
    subj = rep(sprintf('s%d', 1:5), each = 4),
    day  = rep(c(0, 3, 7, 14), 5),
    stringsAsFactors = FALSE )
  tree <- needs_tree(colnames(counts))

  switch(variant,
    grp6    = { meta$grp <- rep(letters[1:6], length.out = n) },
    grp_num = { meta$grp <- rep(c(1.5, 3, 4.5, 6), length.out = n) },
    grp_na  = { meta$grp[c(2, 15)] <- NA; meta$subj[3] <- NA },
    grp_one = { meta$grp <- c(rep('a', 10), rep('b', 9), 'c') },
    props   = { counts <- counts / rowSums(counts) },
    no_tree = { tree <- NULL },
    NULL )

  list(counts = counts, meta = meta, tree = tree)
}


# The calls: each method of each wrapper, as a page calls it, with
# `groups` the column "grp" for a method that models the samples; and
# each of the other functions atima's pages call. Each is a list of `fn`,
# `args` (what a web caller gives, which mieco_resolve() judges), and
# `call`, a function of the dataset that runs it.
needs_calls <- function () {

  out <- list()
  add <- function (fn, args, call) out[[length(out) + 1L]] <<- list(fn = fn, args = args, call = call)
  ns  <- asNamespace('mieco')

  wrappers <- list(
    alpha_test = list(sel = 'test',   input = function (d) shannon(d$counts)),
    da_test    = list(sel = 'test',   input = function (d) d$counts),
    dist_test  = list(sel = 'test',   input = function (d) bray(d$counts)),
    dist_ord   = list(sel = 'method', input = function (d) bray(d$counts)),
    count_ord  = list(sel = 'method', input = function (d) d$counts),
    alpha_div  = list(sel = 'metric', input = function (d) d$counts),
    beta_div   = list(sel = 'metric', input = function (d) d$counts) )

  for (w in names(wrappers)) {
    sel <- wrappers[[w]]$sel
    for (ch in mieco_schema(w)$params[[match(sel, vapply(mieco_schema(w)$params, `[[`, '', 'name'))]]$choices) {
      args <- stats::setNames(list(ch$id), sel)
      if (!is.null(ch$design) && ch$design != 'none') args$groups <- 'grp'
      add(w, args, local({
        w <- w; args <- args; ch <- ch; input <- wrappers[[w]]$input
        function (d) {
          a <- c(list(input(d)), args)
          if (!is.null(args$groups)) a$data <- d$meta
          if ('tree' %in% names(formals(get(w, ns))) || isTRUE(ch$tree) || isTRUE(ch$phylo)) a$tree <- d$tree
          if ('cpus' %in% names(formals(get(w, ns))) || (!is.na(ch$fn) && 'cpus' %in% names(formals(get(ch$fn, ns))))) a$cpus <- 1L
          do.call(get(w, ns), a)
        }
      }))
    }
  }

  # atima's other functions, as its pages call them: `grp` the groups, `x`
  # a numeric variable, `subj` and `day` the subjects and times.
  one <- function (fn, args, extra = list()) add(fn, args, local({
    fn <- fn; args <- args; extra <- extra
    function (d) {
      ex <- lapply(extra, function (e) if (is.function(e)) e(d) else e)
      f <- get(fn, ns)
      do.call(f, c(list(d$counts), args, if ('data' %in% names(formals(f))) list(data = d$meta), ex))
    }
  }))
  one('neutral_model',      list(groups = 'grp'))
  one('core_features',      list(groups = 'grp'))
  one('niche_breadth',      list(groups = 'grp'))
  one('shared_features',    list(groups = 'grp'))
  one('species_accumulation', list(groups = 'grp'))
  one('species_pool',       list(groups = 'grp'))
  one('hill_extrapolation', list(groups = 'grp', incidence = TRUE), list(n_bootstraps = 0L))
  one('lefse',              list(groups = 'grp'))
  one('coda_lasso',         list(y = 'grp'), list(n_folds = 3L))
  one('coda_lasso_pairwise', list(y = 'grp'), list(n_folds = 3L))
  one('elastic_net',        list(y = 'grp'), list(n_folds = 3L))
  one('random_forest',      list(y = 'grp'), list(n_trees = 20L, n_folds = 3L))
  one('simper',             list(groups = 'grp'), list(permutations = 9L))
  one('feature_volatility', list(subjects = 'subj', states = 'day', groups = 'grp'), list(n_trees = 20L))
  one('nmit',               list(subjects = 'subj'))
  one('assembly_processes', list(groups = 'grp'), list(n_draws = 9L, tree = function (d) d$tree))
  one('mpd_ses',            list(), list(n_draws = 9L, tree = function (d) d$tree))
  one('mntd_ses',           list(), list(n_draws = 9L, tree = function (d) d$tree))
  add('alpha_power', list(groups = 'grp', test = 'alpha_wilcoxon'), function (d)
    alpha_power(shannon(d$counts), 'grp', d$meta, test = 'alpha_wilcoxon', n_draws = 20L, sizes = 3:4))
  add('alpha_power', list(test = 'alpha_kruskal', groups = 'grp'), function (d)
    alpha_power(shannon(d$counts), 'grp', d$meta, test = 'alpha_kruskal', n_draws = 20L))
  add('volatility', list(x = 'x', subjects = 'subj', states = 'day', groups = 'grp'), function (d)
    volatility(shannon(d$counts), 'subj', 'day', 'grp', d$meta, n_bootstraps = 10L))
  add('first_differences', list(x = 'x', subjects = 'subj', states = 'day'), function (d)
    first_differences(shannon(d$counts), 'subj', 'day', d$meta))
  add('first_distances', list(subjects = 'subj', states = 'day'), function (d)
    first_distances(bray(d$counts), 'subj', 'day', d$meta))
  add('permanova_power', list(groups = 'grp'), function (d)
    permanova_power(bray(d$counts), 'grp', d$meta, n_draws = 5L, permutations = 99L))
  add('plot_ternary', list(groups = 'grp'), function (d) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    plot_ternary(d$counts, groups = 'grp', data = d$meta)
  })
  add('envfit', list(), function (d) envfit(pcoa(bray(d$counts)), d$meta, permutations = 9L))
  out
}


# One call on one dataset: what mieco_resolve() says of it (its problems;
# those not about the data, `other`, too), and what running it gives (an
# input error's message, or NULL).
needs_outcome <- function (cl, d) {
  sm  <- mieco_data(d$counts, d$meta, d$tree)
  res <- mieco_resolve(cl$fn, cl$args, sm)
  probs <- res$problems
  other <- Filter(function (p) !identical(p$type, 'data'), res$problems)
  ran <- tryCatch({ suppressWarnings(suppressMessages(cl$call(d))); NULL },
                  mieco_input_error = function (e) conditionMessage(e),
                  error = function (e) paste('(not an input error)', conditionMessage(e)))
  list(
    resolve = vapply(probs, `[[`, '', 'message'),
    other   = vapply(other, `[[`, '', 'message'),
    error   = ran )
}


# A numeric column given where a function takes categorical groups (a
# `samples` argument of class "categorical") is not judged: a form offers
# categorical columns there, and the function reads the numbers as levels.
needs_numeric_skip <- function (cl) {
  if (cl$fn %in% c('alpha_test', 'da_test', 'dist_test', 'dist_ord', 'count_ord')) return (FALSE)
  for (p in mieco_schema(cl$fn)$params)
    if (p$name %in% names(cl$args) && identical(p$type, 'samples') && identical(p$class, 'categorical')) return (TRUE)
  FALSE
}

# Runs that work although mieco_resolve() finds a need unmet, with the
# reason the need stands: by "fn(method)@variant".
NEEDS_LENIENT <- c(
  'hill_extrapolation(grp)@props' = 'With `incidence = TRUE` it reads presence alone; it models counts otherwise.' )
for (m in c('dirmult_ttest', 'dirmult_lm', 'maaslin3', 'indicator_species', 'metagenomeseq', 'metagenomeseq_zig', 'rademu'))
  NEEDS_LENIENT[[paste0('da_test(', m, ')@props')]] <- 'Models whole-number counts, but reads other values without refusing them.'
rm(m)


# Every call on every dataset: a data frame of fn, args (the method),
# variant, resolve (its first data problem, or NA), error (the run's, or
# NA) and agree: whether mieco_resolve() refuses exactly the runs that
# fail (or the run is in NEEDS_LENIENT).
needs_table <- function (variants = names(NEEDS_VARIANTS), calls = needs_calls()) {
  rows <- list()
  for (v in variants) {
    d <- needs_data(v)
    for (cl in calls) {
      if (v == 'grp_num' && needs_numeric_skip(cl)) next
      o <- needs_outcome(cl, d)
      rows[[length(rows) + 1L]] <- data.frame(
        fn      = cl$fn,
        method  = if (length(cl$args)) paste0('', cl$args[[1L]]) else '',
        variant = v,
        resolve = if (length(o$resolve)) o$resolve[[1L]] else NA_character_,
        other   = if (length(o$other)) o$other[[1L]] else NA_character_,
        error   = if (is.null(o$error)) NA_character_ else o$error,
        stringsAsFactors = FALSE )
    }
  }
  df <- do.call(rbind, rows)
  key <- paste0(df$fn, '(', df$method, ')@', df$variant)
  df$agree <- (is.na(df$resolve) == is.na(df$error)) | (key %in% names(NEEDS_LENIENT) & is.na(df$error))
  df
}
