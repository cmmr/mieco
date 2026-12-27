# atima's contract. atima (github.com/cmmr/atima), the lab's web application, is an R
# program that builds its forms from mieco_schema(), checks and draws them by
# mieco_resolve(), and reads mieco's results. This file is what it asks of them and
# what it does with what comes back, as plain expectations: one that fails here is a
# change that breaks atima, to be made there first, or not at all.
#
# Read from atima 569498f7b6ff6aaba749156d7f160f4d1124077e (2026-12-26). To refresh it:
# `Rscript data-raw/atima_contract.r <a checkout of atima>` prints the table of its steps;
# the rest was read from
#   R/schema.R, R/schema-methods.R, R/split.R, R/controls.R, R/arrows.R, R/level-order.R,
#   R/schema-switches.R, R/mieco-calls.R        what is read of the schema,
#   R/needs.R, R/result-notes.R, R/worker-page.R   of mieco_resolve()'s answers, and of results,
#   inst/www/js/schema.js, js/controls.js       in the browser, which gets the schema as JSON.
# (`git -C <atima> diff 569498f <new> -- R inst/www/js` shows what to look at.)
# Nothing of atima is needed to run it.


#------------------------------------------------------------------------------
# The functions of the steps of its pages, with the arguments that atima names itself
# (it gives them, hides them or words them; of a wrapper, also its methods'), and what it
# sets some to. Several functions are one step, whose method decides.
#------------------------------------------------------------------------------
ATIMA_STEPS <- list(
  'alpha_div' = list(args = 'metric', set = list(list(metric = 'shannon'))),
  'alpha_power' = list(args = 'test x', set = list(list(test = 'alpha_lm'))),
  'alpha_test' = list(args = 'given test x', set = list(list(test = 'alpha_kruskal'))),
  'assembly_processes' = list(args = ''),
  'assoc_cohesion' = list(args = 'x'),
  'assoc_network' = list(args = 'x'),
  'assoc_network_random' = list(args = 'net'),
  'assoc_network_robustness' = list(args = 'net'),
  'assoc_network_vulnerability' = list(args = 'net'),
  'assoc_pairs' = list(args = 'x'),
  'assoc_rmt' = list(args = 'thresholds x'),
  'batch_correct' = list(args = 'control method', set = list(list(method = 'conqur'))),
  'beta_div' = list(args = 'clust counts metric pairs', set = list(list(metric = 'bray'), list(metric = 'jensen'))),
  'beta_partition' = list(args = 'clust pairs'),
  'bioenv' = list(args = 'dm formula'),
  'coda_lasso' = list(args = 'y'),
  'coda_lasso_pairwise' = list(args = 'y'),
  'coinertia' = list(args = 'x_method y y_method', set = list(list(x_method = 'ca', y_method = 'pca_scaled'))),
  'composition_power' = list(args = ''),
  'core_abundance' = list(args = 'data groups'),
  'core_features' = list(args = ''),
  'core_occupancy' = list(args = ''),
  'cross_assoc' = list(args = 'y y_norm'),
  'ctf' = list(args = 'max_iters max_power_iters min_feature_count min_feature_frequency min_sample_count n_axes n_starts states subjects tol'),
  'da_sensitivity' = list(args = 'taxonomy term test', set = list(list(test = 'ancombc2'))),
  'da_test' = list(args = 'phi_formula taxonomy term test', set = list(list(test = 'linda'))),
  'dbmem' = list(args = 'space'),
  'decontam' = list(args = 'neg'),
  'decontam_not' = list(args = 'neg'),
  'dist_ord count_ord' = list(args = 'dm'),
  'dist_test' = list(args = 'dm formula given groups test y', set = list(list(test = 'permanova'), list(test = 'permdisp'), list(test = 'mantel'))),
  'distance_decay' = list(args = 'dm space'),
  'dysbiosis_score' = list(args = 'control dm'),
  'enterotype dmm valencia' = list(args = 'x'),
  'envfit' = list(args = 'axes counts formula norm ord pseudocount'),
  'feature_assoc' = list(args = 'method', set = list(list(method = 'sparcc'))),
  'feature_volatility' = list(args = ''),
  'first_differences' = list(args = 'norm pseudocount x'),
  'first_distances' = list(args = 'dm'),
  'forward_select' = list(args = 'formula x'),
  'geo_dist' = list(args = 'radius space units'),
  'halla' = list(args = 'fnr max_freq y y_norm'),
  'hill_extrapolation' = list(args = ''),
  'hill_standardize' = list(args = ''),
  'icamp' = list(args = 'conf_threshold max_distance min_bin_size taxa_dm'),
  'log_ratio balance' = list(args = ''),
  'mantel_correlogram' = list(args = 'dm y'),
  'mantel_regression' = list(args = 'dm'),
  'mntd_ses' = list(args = ''),
  'moran_i' = list(args = 'space x'),
  'mpd_ses' = list(args = ''),
  'neutral_model' = list(args = ''),
  'niche_breadth' = list(args = ''),
  'niche_breadth_test' = list(args = ''),
  'nodf' = list(args = ''),
  'nodf_test' = list(args = ''),
  'normalize' = list(args = 'norm', set = list(list(norm = 'percent'))),
  'permanova' = list(args = 'by dm formula groups permutations plots strata'),
  'permanova_power' = list(args = 'dm'),
  'phylo_signal' = list(args = 'breaks formula n_classes taxa_dm'),
  'plot_abundance' = list(args = ''),
  'plot_composition' = list(args = ''),
  'plot_ternary' = list(args = ''),
  'principal_response_curves' = list(args = ''),
  'procrustes' = list(args = 'n_axes ord target'),
  'procrustes_test' = list(args = 'n_axes ord target'),
  'random_forest' = list(args = 'y'),
  'rarefaction_curve' = list(args = ''),
  'rpca_joint' = list(args = 'counts distances max_iters min_feature_count min_feature_frequency min_sample_count n_axes n_test_samples norm shared_names test_samples'),
  'shared_features' = list(args = ''),
  'simper' = list(args = ''),
  'sourcetracker feast' = list(args = 'environments method sources', set = list(list(method = 'sourcetracker', environments = TRUE))),
  'species_accumulation' = list(args = ''),
  'species_pool' = list(args = ''),
  'stochasticity_ratio' = list(args = ''),
  'titan' = list(args = 'counts gradient index min_split n_bootstraps permute', set = list(list(permute = 'gradient', n_bootstraps = 100))),
  'varpart varpart_hierarchical' = list(args = 'chisquare norm permutations pseudocount x'),
  'volatility' = list(args = 'x'),
  'zero_pattern' = list(args = '')
)
steps <- names(ATIMA_STEPS)
fns   <- unique(unlist(strsplit(steps, ' ', fixed = TRUE)))

# Others that it calls, with the arguments it gives by name.
ATIMA_CALLS <- list(
  mieco_schema = 'fn', mieco_resolve = c('fn', 'args', 'data', 'kind', 'supplies', 'labels'), mieco_data = c('counts', 'data'),
  methods_text = c('x', 'format'), result_parts = 'x', split_level = 'x', count_rollup = 'counts', filter_features = 'counts',
  rarefy = c('counts', 'depth', 'seed'), ord_biplot = c('ord', 'counts', 'norm'), ord_surface = c('ord', 'y', 'data'),
  plot_contour = 'x', plot_tree = c('tree', 'type', 'labels'), log_ratio_features = 'n' )
for (fn in names(ATIMA_CALLS)) {
  expect_true(fn %in% getNamespaceExports('mieco'), info = fn)
  expect_identical(setdiff(ATIMA_CALLS[[fn]], names(formals(get(fn)))), character(0), info = fn)
}


#------------------------------------------------------------------------------
# mieco_schema(): `names(mieco_schema())` are the functions, and nothing else.
#------------------------------------------------------------------------------
schema <- mieco_schema()
expect_identical(sort(names(schema)), sort(getNamespaceExports('mieco')))
expect_identical(setdiff(fns, names(schema)), character(0))

named   <- function (l) stats::setNames(l, vapply(l, `[[`, '', 'name'))
one     <- function (x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
# There are 100,000 things to look at: what is wrong is gathered, and said at the end of each part.
wrong   <- character(0)
holds   <- function (ok, info) if (!isTRUE(ok)) wrong <<- c(wrong, info)
no_more <- function (x, known, info) if (length(more <- setdiff(x, known))) wrong <<- c(wrong, paste0(info, ': ', paste(more, collapse = ', ')))
all_well <- function () {
  expect_identical(wrong, character(0), info = paste(utils::head(wrong, 20L), collapse = '\n'))
  wrong <<- character(0)
}

# What an argument's `type` may be: atima has a control for each, or leaves it out.
TYPES <- c('logical', 'integer', 'number', 'string', 'choice', 'samples', 'columns', 'features', 'levels', 'model', 'rank', 'column_sets', 'list',
           'counts', 'dist', 'tree', 'ordination', 'alpha', 'result', 'table', 'metadata', 'object', 'dots')
# The conditions that the browser reads itself (js/schema.js, condHolds()); it takes any
# other to hold, for the server to judge.
CONDITIONS <- c('param', 'is', 'not', 'some', 'none', 'above', 'not_null', 'is_null', 'min', 'max', 'exclusive_min', 'exclusive_max', 'ordered',
                'constant_within')
bare <- function (conds) unlist(lapply(conds, function (c) if (is.null(c$any)) list(c) else c$any), recursive = FALSE)

check_argument <- function (p, of) {
  at <- paste(of, p$name)
  holds(one(p$name) && one(p$type) && one(p$desc), at)
  no_more(p$type, TYPES, at)
  # Those that are there only when they say something: TRUE, a sentence, a number, a name.
  for (f in c('r_only', 'required', 'vary', 'exclusive_min', 'exclusive_max')) holds(is.null(p[[f]]) || isTRUE(p[[f]]), paste(at, f))
  for (f in c('null', 'auto', 'note', 'from', 'of', 'to', 'via', 'class', 'made_by', 'choices_attr', 'choices_part'))
    holds(is.null(p[[f]]) || one(p[[f]]), paste(at, f))
  for (f in c('min', 'max', 'max_n')) holds(is.null(p[[f]]) || (is.numeric(p[[f]]) && length(p[[f]]) == 1L), paste(at, f))
  for (f in c('forms', 'methods', 'choices_not')) holds(is.null(p[[f]]) || is.character(p[[f]]), paste(at, f))
  if (!is.null(p$class)) no_more(p$class, c('categorical', 'numeric', 'any'), at)
  if (!is.null(p$auto)) holds(identical(p[['default']], 'auto'), at)
  if (p$type == 'model') no_more(names(p$model), c('random', 'condition', 'splines', 'smooths', 'columns'), at)
  if (!is.null(p$model)) no_more(p$model$random, c('none', 'intercept', 'slopes'), at)
  # A method's row, or a plain word or number.
  if (!is.null(p$from)) for (ch in p$choices) {
    if (p$from == 'wrappers') break   # (list_methods() is on no page.)
    at2 <- paste(at, ch$id)
    holds(one(ch$id) && one(ch$name), at2)
    holds(is.character(ch$fn) && length(ch$fn) == 1L, at2)   # NA: a normalization
    holds(is.character(ch$aliases), at2)
    if (p$from != 'gradients') {
      no_more(ch$tier, c('recommended', 'standard', 'specialist', NA), at2)
      holds(is.character(ch$use_when), at2)
      no_more(ch$input, c('counts', 'proportions', 'abundances', 'distances', 'values', NA), at2)
    }
    if (p$from == 'gradients') holds(is.character(ch$colors) && length(ch$colors) > 1L, at2)
    if (!is.null(ch$design) && is.character(ch$design)) no_more(ch$design, c('none', 'groups', 'model', 'batch'), at2)
    if (!is.null(ch$needs)) no_more(names(ch$needs), c('values', 'tree', 'min_samples', 'min_features', 'more_samples_than_features'), at2)
  }
  else if (!is.null(p$choices)) holds(is.atomic(p$choices), at)
  no_more(unlist(lapply(bare(p$when), names)), CONDITIONS, at)
  for (c in bare(p$when)) holds(one(c$param), at)
}
SHOWN <- function (x) no_more(names(x), c('shows', 'shared_axes', 'one_figure', 'args'), 'a split plot')

for (fn in names(schema)) {
  e <- schema[[fn]]
  holds(identical(e$fn, fn), fn)
  holds(is.list(e$params) && is.null(names(e$params)), fn)
  for (p in e$params) check_argument(p, fn)
  holds(is.null(e$count_values) || one(e$count_values), fn)
  for (r in e$rules) no_more(names(r), c('when', 'one_of', 'any_of', 'requires', 'forbids', 'why'), fn)
  if (!is.null(e$split)) {
    holds(is.numeric(e$split$max_columns) && is.logical(e$split$adjust) && is.list(e$split$plots), fn)
    no_more(unlist(e$split$plots), c('panels', 'combined'), fn)
    holds(is.null(e$split$follows) || one(e$split$follows), fn)
  }
  for (k in names(e$kinds)) {
    x <- e$kinds[[k]]
    holds(one(x$page) && is.logical(x$default) && is.character(x$plots) && is.list(x$args), paste(fn, k))
    for (p in c(x$args, x$split$args)) check_argument(p, paste0(fn, ':', k))
    if (!is.null(x$split)) SHOWN(x$split)
  }
}
all_well()

# A selector is `metric`, `method` or `test`, with a registry's rows, and the wrapper's `...` names
# it in `to`; the row's `fn` is the function whose arguments the method adds.
selector <- function (fn) Find(function (p) p$name %in% c('metric', 'method', 'test') && !is.null(p$from), schema[[fn]]$params)
takes    <- function (fn) {
  sel <- selector(fn)
  via <- named(schema[[fn]]$params)[['...']]$via
  own <- unlist(lapply(c(fn, via, unlist(lapply(sel$choices, `[[`, 'fn'))), function (f) if (!is.na(f)) names(named(schema[[f]]$params))))
  unique(own)
}
for (fn in c('alpha_test', 'da_test', 'dist_test', 'dist_ord', 'count_ord', 'batch_correct', 'da_sensitivity')) {
  sel <- selector(fn)
  expect_identical(named(schema[[fn]]$params)[['...']]$to, sel$name, info = fn)
  expect_true(all(vapply(sel$choices, `[[`, '', 'fn') %in% names(schema)), info = fn)
}
for (fn in c('alpha_div', 'beta_div', 'feature_assoc', 'alpha_power')) expect_true(!is.null(selector(fn)), info = fn)

# Each step's functions have the arguments that atima names, and take what it sets.
for (s in steps) {
  of   <- strsplit(s, ' ', fixed = TRUE)[[1L]]
  args <- strsplit(ATIMA_STEPS[[s]]$args, ' ', fixed = TRUE)[[1L]]
  # (Of several functions without a selector, `method` is atima's own.)
  no_more(setdiff(args, if (length(of) > 1L) 'method'), unlist(lapply(of, takes)), s)
  if (length(of) == 1L) for (set in ATIMA_STEPS[[s]]$set) {
    bad <- Filter(function (p) p$type == 'invalid', mieco_resolve(of, set)$problems)
    expect_identical(length(bad), 0L, info = paste(s, unlist(set), collapse = ' '))
  }
}

# What a function of a step returns says how it is drawn: its plots are plot_*() functions, whose
# `kinds` have one of its kinds.
for (fn in setdiff(fns, grep('^plot_', fns, value = TRUE))) {
  ret <- schema[[fn]]$returns
  expect_true(is.character(ret$kind) && length(ret$kind) > 0L, info = fn)
  for (pl in ret$plots) {
    kinds <- schema[[paste0('plot_', pl)]]$kinds
    if (!any(ret$kind %in% names(kinds))) expect_true(isTRUE(ret$plots_depend) || pl %in% names(schema[[fn]]$split$plots), info = paste(fn, pl))
    else expect_true(length(intersect(ret$kind, names(kinds))) > 0L, info = paste(fn, pl))
  }
  expect_true(is.null(ret$parts) || is.character(ret$parts), info = fn)
}
# (And what it asks by name of the schema.)
expect_identical(named(schema$plot_tree$params)$type$name, 'type')
expect_true(length(named(schema$plot_tree$params)$type$choices) > 1L)
expect_true('add' %in% names(named(schema$plot_contour$kinds$ord_surface$args)))
expect_identical(named(schema$ord_biplot$params)$norm$from, 'norms')
expect_true(any(vapply(schema$plot_abundance$params, function (p) identical(p$from, 'gradients'), NA)))


#------------------------------------------------------------------------------
# mieco_data(), and the summary that atima makes itself (check_data()).
#------------------------------------------------------------------------------
meta <- data.frame(
  row.names = rownames(mieco::ex_counts),
  status = c('a', 'a', 'b', 'b'), subject = c('s1', 's2', 's1', NA), day = c(0, 7, 0, 7), dose = factor(c('low', 'high', 'low', 'high'), levels = c('low', 'high')),
  stringsAsFactors = FALSE )
known <- mieco_data(mieco::ex_counts, meta, mieco::ex_tree)
no_more(names(known), c('columns', 'features', 'tips', 'ranks', 'n_samples', 'n_features', 'tree', 'values'), 'mieco_data()')
expect_identical(known$values, 'counts')
expect_identical(names(known$columns), names(meta))
expect_identical(known$columns$status[c('class', 'levels', 'n', 'n_missing', 'factor')], list(class = 'categorical', levels = c('a', 'b'), n = c(2, 2), n_missing = 0L, factor = FALSE))
expect_identical(known$columns$day[c('class', 'n_distinct')], list(class = 'numeric', n_distinct = 2L))
expect_true('day' %in% known$columns$dose$constant && !'status' %in% known$columns$dose$constant)

summary <- function (n = 40L, values = 'counts') structure(
  list(
    columns = list(
      Status  = list(class = 'categorical', levels = c('a', 'b'), n = c(20, 20), n_missing = 0, factor = FALSE),
      Site    = list(class = 'categorical', levels = c('gut', 'oral', 'skin'), n = c(20, 10, 9), n_missing = 1),
      Subject = list(class = 'categorical', levels = paste0('s', 1:10), n = rep(4, 10), n_missing = 0, constant = 'Status'),
      Age     = list(class = 'numeric', n_distinct = 31, n_missing = 0),
      Day     = list(class = 'categorical'),                       # A numeric column taken as categories.
      `Body Site` = list(class = 'categorical', levels = c('l', 'r')) ),
    ranks = c('Phylum', 'Genus'), tree = FALSE, features = paste0('F', 1:12), n_features = 12L, n_samples = n, values = values ),
  # (Attributes of atima's own, which mieco leaves alone.)
  features = paste0('F', 1:12), n_samples = 41, rank = 'Genus', rank_auto = TRUE, orders = list(Site = c('oral', 'gut')) )
# A project without metadata.
bare_summary <- list(columns = structure(list(), names = character(0)), ranks = NULL, tree = TRUE)


#------------------------------------------------------------------------------
# mieco_resolve(): the state of a form. atima gives `supplies` (the arguments that its worker
# gives itself) and `labels`, and reads every field of the answer.
#------------------------------------------------------------------------------
check_answer <- function (r, info) {
  holds(identical(names(r), c('fn', 'method', 'ok', 'args', 'problems', 'notes', 'params', 'choices')), info)
  holds(identical(r$ok, length(r$problems) == 0L), info)
  holds(identical(is.null(r$args), !r$ok), info)
  for (p in r$problems) {
    holds(is.null(p$arg) || one(p$arg), info)
    holds(one(p$message) && grepl('[.]$', p$message), info)   # (atima takes the full stop off.)
    no_more(p$type, c('missing', 'invalid', 'data'), info)
    holds(one(p$code), info)
  }
  for (nm in names(r$params)) {
    p <- r$params[[nm]]
    holds(is.logical(p$active) && is.logical(p$required) && is.logical(p$r_only) && 'default' %in% names(p), paste(info, nm))
    holds(if (p$active) is.null(p$why) else one(p$why), paste(info, nm))
  }
  for (nm in names(r$choices)) holds(all(vapply(r$choices[[nm]], function (w) is.null(w) || one(w), NA)), paste(info, nm))
  for (n in r$notes) holds(one(n$arg) && one(n$message) && is.list(n$levels), info)
}
labels_of <- function (specs) {
  lab <- lapply(named(specs), function (p) {
    if (p$type != 'choice' || !is.null(p$from) || !is.character(p$choices)) return (paste('Box', p$name))
    list(label = paste('Box', p$name), choices = stats::setNames(paste('word', p$choices), p$choices))
  })
  lab[names(lab) != '...']
}
of_type <- function (fn, type) names(Filter(function (p) p$type == type, named(schema[[fn]]$params)))

for (s in steps) for (fn in strsplit(s, ' ', fixed = TRUE)[[1L]]) {
  supplies <- c(names(Filter(function (p) isTRUE(p$r_only), named(schema[[fn]]$params))), 'data')
  set      <- if (grepl(' ', s, fixed = TRUE)) list() else c(ATIMA_STEPS[[s]]$set, list(list()))[[1L]]
  wired    <- lapply(stats::setNames(nm = intersect(of_type(fn, 'samples'), c('groups', 'batch', 'subjects', 'y'))),
                     function (a) c(groups = 'Status', batch = 'Site', subjects = 'Subject', y = 'Status')[[a]])
  args     <- c(set, wired[setdiff(names(wired), names(set))])
  for (data in list(summary(), summary(3L, 'proportions'), bare_summary)) {
    r <- mieco_resolve(fn, args, data, supplies = supplies, labels = labels_of(schema[[fn]]$params))
    check_answer(r, fn)
    # Every argument of the function is there, and the method's.
    expect_identical(setdiff(names(named(schema[[fn]]$params)), c(names(r$params), '...')), character(0), info = fn)
    sel <- selector(fn)
    if (!is.null(sel)) expect_identical(names(r$choices[[sel$name]]), vapply(sel$choices, `[[`, '', 'id'), info = fn)
  }
  # A column that isn't there, and an argument that isn't.
  for (a in names(wired)[1L]) if (!is.na(a)) {
    r <- mieco_resolve(fn, stats::setNames(list('Nope'), a), summary(), supplies = supplies)
    expect_true(any(vapply(r$problems, function (p) identical(p$arg, a) && p$type == 'invalid', NA)), info = fn)
  }
  expect_false(mieco_resolve(fn, list(no_such_argument = 1), summary())$ok, info = fn)
}
all_well()

# The figure of a result: `kind`, its kind (as the schema names it), or the result itself.
for (fn in grep('^plot_', names(schema), value = TRUE)) for (k in names(schema[[fn]]$kinds))
  if (is.null(schema[[fn]]$kinds[[k]]$split_only))
    check_answer(mieco_resolve(fn, list(), summary(), k, labels = labels_of(schema[[fn]]$kinds[[k]]$args)), paste(fn, k))
all_well()

# The words that atima looks for in messages (R/result-notes.R, R/split.R, R/needs.R), until it reads
# `code` and `columns` in their place.
words <- function (...) { r <- mieco_resolve(...); c(r$problems, list(list(message = '')))[[1L]] }
p <- words('permanova', list(groups = 'Site', plots = 'Subject'), summary(), labels = list(groups = 'Groups', plots = list(label = 'Subjects')))
expect_true(grepl('must (be|test what is) the same in all the samples of each of ', p$message))
expect_identical(regmatches(p$message, regexec('"([^"]*)" changes within "([^"]*)"[.]$', p$message))[[1L]][-1L], c('Site', 'Subject'))
expect_identical(p[c('arg', 'type', 'code', 'columns')], list(arg = 'groups', type = 'data', code = 'column_varies', columns = c('Site', 'Subject')))
p <- words('permanova', list(groups = 'Site', split = 'Site'), summary(), labels = list(groups = 'Groups', split = 'Split by'))
expect_true(grepl('both use', p$message, fixed = TRUE))
expect_identical(p[c('arg', 'code', 'columns')], list(arg = 'split', code = 'split_column', columns = 'Site'))

# With labels, in the form's words: an argument by its label, a choice by its word, a method by its name.
r <- mieco_resolve('maaslin2', list(groups = 'Status', norm = 'clr', transform = 'log'), summary(),
                   labels = list(norm = 'Normalization', transform = list(label = 'Transform', choices = c(log = 'the logarithm'))))
expect_identical(r$problems[[1L]]$message, "Normalization can't be Centered Log Ratio when Transform is the logarithm.")

# An argument that only the worker gives is `r_only`, and `active` says whether it is wanted.
r <- mieco_resolve('hill_extrapolation', list(), summary(), supplies = c('counts', 'data'))
expect_identical(r$params$data[c('r_only', 'active')], list(r_only = TRUE, active = FALSE))
# A formula not given: the columns that it stands for, and why the others aren't among them.
r <- mieco_resolve('envfit', list(), summary(), supplies = c('ord', 'data'))
expect_true(is.character(r$params$formula$default_columns$columns))
expect_true(is.list(r$params$formula$default_columns$left_out))
# A model as its parts, as the browser sends it, comes back as text; a method as its id.
r <- mieco_resolve('da_test', list(test = 'linda', groups = 'Status', formula = list(terms = list('Status', 'Age'), random = list(group = 'Subject'))), summary())
expect_true(r$ok)
expect_identical(r$args[c('test', 'groups', 'formula')], list(test = 'linda', groups = 'Status', formula = '~ Status + Age + (1 | Subject)'))
# "auto", and NULL.
expect_true(mieco_resolve('rarefy', list(depth = 'auto'))$ok)
expect_identical(mieco_resolve('assoc_pairs', list(threshold = 'auto'), supplies = 'x')$args, list(threshold = 'auto'))

# Text that a request holds is read, and never run (atima's REVAMP.md, 2026-12-24).
ran <- FALSE
run <- function (...) { ran <<- TRUE; 'Status' }
assign('atima_contract_run', run, envir = globalenv())
for (text in c('(atima_contract_run())~Status', '{atima_contract_run()}', '~ Status + atima_contract_run(Age)', '~ `atima_contract_run()`', 'atima_contract_run() ~ Status', '~ I(atima_contract_run())'))
  for (a in c('formula', 'groups', 'strata', 'split', 'by')) for (d in list(summary(), meta, NULL))
    check_answer(mieco_resolve('permanova', stats::setNames(list(text), a), d), text)
all_well()
rm(list = 'atima_contract_run', envir = globalenv())
expect_false(ran)


#------------------------------------------------------------------------------
# Results: what atima reads of any, beside as.data.frame().
#------------------------------------------------------------------------------
set.seed(2)
counts <- matrix(stats::rpois(16 * 8, 20) + 1L, 16, 8, dimnames = list(paste0('S', 1:16), paste0('F', 1:8)))
study  <- data.frame(row.names = rownames(counts), g = rep(c('a', 'b'), 8), x = 1:16)
quiet  <- function (expr) suppressWarnings(suppressMessages(expr))
rare   <- quiet(rarefy(counts, seed = 1))
dm     <- quiet(beta_div(rare, 'bray', cpus = 1L))
results <- quiet(list(
  distances = dm, ordination = dist_ord(dm, 'pcoa'), test = dist_test(dm, 'permanova', 'g', study, permutations = 9, seed = 1),
  alpha = alpha_test(alpha_div(rare, 'shannon'), 'alpha_kruskal', groups = 'g', data = study), da = da_test(rare, 'linda', 'g', study) ))
for (nm in names(results)) {
  info <- attr(results[[nm]], '.mieco', exact = TRUE)
  expect_true(is.character(info$kind) && length(info$kind) > 0L, info = nm)
  expect_true(is.character(info$plots) && length(info$plots) > 0L, info = nm)
  expect_true(one(info$title), info = nm)
  expect_true(is.list(info$history) && length(info$history) > 1L, info = nm)
  expect_true(all(paste0('plot_', info$plots) %in% names(schema)), info = nm)
  expect_true(inherits(results[[nm]], 'mieco'), info = nm)
  expect_true(is.data.frame(as.data.frame(results[[nm]])), info = nm)
  expect_true(is.character(result_parts(results[[nm]])) || is.null(result_parts(results[[nm]])), info = nm)
  expect_true(is.character(methods_text(results[[nm]], format = 'text')), info = nm)
}
expect_identical(attr(rare, '.mieco')$history[[1L]]$fn, 'rarefy')

# What it catches: an input error with its `arg`; what "auto" chose; and the refusal of a table
# that was transformed already, of whose words it cuts the end.
e <- tryCatch(permanova(dm, 'nope', study), error = identity)
expect_true(inherits(e, 'mieco_input_error') && identical(e$arg, 'groups'))
m <- tryCatch(rarefy(counts), message = identity)
expect_true(inherits(m, 'mieco_auto'))
expect_identical(m[c('fn', 'arg')], list(fn = 'rarefy', arg = 'depth'))
expect_true(is.numeric(m$value) && all(c('value', 'columns') %in% names(m)))
e <- tryCatch(shannon(normalize(counts, 'clr')), error = identity)
expect_true(inherits(e, 'mieco_norm_error') && grepl('. Start from the untransformed table', conditionMessage(e), fixed = TRUE))

# The contours that it draws over an ordination, whose labels' size goes on to R's contour().
fit <- quiet(ord_surface(results$ordination, study$x))
pdf(NULL)
expect_true({ quiet({ plot(results$ordination); plot_contour(fit, add = TRUE, labcex = 0.8) }); TRUE })
invisible(dev.off())
