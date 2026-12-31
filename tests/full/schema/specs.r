# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# The argument specs behind mieco_schema() and mieco_check().
#
# PARAM_SPECS describes each argument NAME once, as the glossary
# (plans/parameter_names.md) gives each name one meaning. FN_PARAMS
# overrides it for one function: a spec with a `type` replaces the name's,
# one without changes only the fields it gives (NULL removes a field).
# Every formal of every export, and every argument of the drawing function
# of each kind of result (plot_mieco_<kind>, whose arguments the plot_*()
# functions take), must resolve to a spec; tests/full/{build,validation}/test-mieco_schema.r
# fails on one that doesn't, and on a spec for a formal that no longer
# exists.
#
# A spec is a plain list; `type` is required:
#
#   logical, integer, number, string, choice
#              A value. Scalars unless `max_n` says otherwise.
#   counts, dist, tree, ordination, alpha, result, table, list, function,
#   metadata, dots, object
#              An R object (or `...`): R-only, never from a web form.
#   samples    One value per sample: a column name of `data` (`class` says
#              which kind of column), or the values.
#   columns    Column names of `data`.
#   features   Features of `counts`: names, indices, or a logical vector.
#   levels     Values of the `samples` argument named in `of`.
#   model      A model formula; `model` says which parts it takes (see
#              model_spec()).
#
# Other fields:
#
#   choices    Fixed choices; FORMALS reads them from the default, c(...),
#              as match.arg() does. `from` instead names a registry
#              (SCHEMA_REGISTRIES).
#   min, max   Limits, inclusive; `exclusive_min`, `exclusive_max` make them
#              strict.
#   max_n      How many values: 1 (the default for values), a number, or
#              NA (any number).
#   class      For samples and columns: 'categorical', 'numeric' or 'any'.
#   of         For levels: the argument whose values they are.
#   forms      The forms accepted, when there are several: 'logical',
#              'integer', 'number', 'string', 'choice', 'values' (a vector
#              given directly), 'matrix', 'function', 'list', 'formula'.
#   null       A note on what NULL means, where the help text doesn't say;
#              TRUE to accept NULL. A NULL default always accepts it.
#   to         For `...` of a wrapper: the selector whose method takes them.
#   vary       For `...` of da_sensitivity(): TRUE, the method's settings
#              (DA_SETTINGS) take several values, or TRUE.
#   via        For `...` of da_sensitivity(): 'da_test', the wrapper whose
#              arguments after its selector `...` takes too, with its
#              rules and design. For that of feature_volatility():
#              'random_forest', whose arguments named in `choices` it takes,
#              with the `default` of those whose own is another there.
#   r_only     Only an R caller can give it.
#   when       Conditions under which it has any effect (see when_is()).
#              mieco_schema() adds those of the function's rules that
#              forbid it (rule_as_when()).
#   choices_in, choices_part, choices_not, choices_attr
#              For an argument of a kind's drawing function: where in the
#              result drawn its choices are (CHOICES_IN, CHOICES_NOT, CHOICES_ATTR).
#   default_columns
#              For a `formula` that, not given, stands for columns of `data`:
#              which (DEFAULT_COLUMNS()).
#   methods    For an argument of a kind's drawing function that only the
#              results of some methods use: their ids (PLOT_ARG_METHODS).
#   made_by    For a result: the functions whose results it takes.
#   note       Anything else a caller needs to know.
#------------------------------------------------------------------------------

# nocov start: run when the package is built, to make the schema's tables (before covr traces)
arg <- function (type, ...) {
  x <- list(type = type, ...)
  x[!vapply(x, is.null, logical(1))]
}
# nocov end

# Choices read from the formal's default, c('a', 'b'), the first the
# effective default.
FORMALS <- quote(formals)

# nocov start: run when the package is built, to make the schema's tables (before covr traces)
when_is  <- function (param, ...) list(param = param, is     = c(...))
when_not <- function (param, ...) list(param = param, not    = c(...))
when_set <- function (param)      list(param = param, not_null = TRUE)
# For an argument of several values: at least one of them (or none) is
# one of these.
when_some <- function (param, ...) list(param = param, some = c(...))
when_none <- function (param, ...) list(param = param, none = c(...))
# A number greater than another argument's; it holds when either isn't a
# number (such as "auto", which the function resolves itself).
when_above <- function (param, other) list(param = param, above = other)
# Any one of these conditions (for an argument's `when`, whose conditions
# must otherwise all hold).
when_any <- function (...)        list(any = list(...))
when_null <- function (param)     list(param = param, is_null = TRUE)
# Not given: "auto", its default, or NULL, which means the same.
when_auto <- function (param)     when_any(when_null(param), when_is(param, 'auto'))
# For samples: the number of distinct values (a column's levels).
when_levels <- function (param, n) list(param = param, n_levels = n)
# For samples: numeric, or at most this many distinct values.
when_max_levels <- function (param, n) list(param = param, max_levels = n)
# For samples: at least this many distinct values.
when_min_levels <- function (param, n) list(param = param, min_levels = n)
# For samples: a column (or values) of this class, 'categorical' or 'numeric'.
when_class <- function (param, class) list(param = param, class = class)
# For samples: every distinct value has at least this many samples.
when_min_per_level <- function (param, n) list(param = param, min_per_level = n)
# For samples: no missing values.
when_complete <- function (param) list(param = param, complete = TRUE)
# For samples: numeric, or a factor (levels in an order).
when_ordered <- function (param) list(param = param, ordered = TRUE)
# For samples: fewer distinct values than this share of the samples
# (rounded down), a number or the name of the argument that holds it.
when_levels_below <- function (param, share) list(param = param, levels_below_samples = share)
# For samples (or `formula`, of its tested terms): the same in all the
# samples of each level of the column that another argument names.
when_constant_within <- function (param, other) list(param = param, constant_within = other)
when_min <- function (param, min, exclusive = FALSE)
  c(list(param = param, min = min), if (exclusive) list(exclusive_min = TRUE))
when_max <- function (param, max, exclusive = FALSE)
  c(list(param = param, max = max), if (exclusive) list(exclusive_max = TRUE))
# nocov end

# Common shapes.
LGL      <- arg('logical')
LGL_N    <- arg('logical', max_n = NA)
INT0     <- arg('integer', min = 0)
INT1     <- arg('integer', min = 1)
INT2     <- arg('integer', min = 2)
NUM      <- arg('number')
NUM0     <- arg('number', min = 0)
POS      <- arg('number', min = 0, exclusive_min = TRUE)
PROB     <- arg('number', min = 0, max = 1)
PROB_OPEN <- arg('number', min = 0, max = 1, exclusive_min = TRUE, exclusive_max = TRUE)
# The rule of filter_features(), core_features() and shared_features()
# (R/feature_rule.r).
FR_DETECTION  <- arg('number', min = 0, note = '0: any non-zero value; above 0 and below 1: a share of each sample\'s total; 1 or more: in the table\'s units. Inclusive (>=) but for 0.')
FR_PREVALENCE <- arg('number', min = 0, note = 'Above 0 and below 1: a share of the samples; 1 or more: a whole number of samples; 0: no condition. Inclusive (>=).')
FR_TOTAL      <- arg('number', min = 0, note = '0: no condition; above 0 and below 1: a share of the table\'s total; 1 or more: the feature\'s sum, in the table\'s units. Inclusive (>=).')
STR      <- arg('string')
CHOICE   <- arg('choice', choices = FORMALS)
COL      <- arg('string', note = 'A color, as R names them (see grDevices::colors()) or "#RRGGBB".')
COLS     <- arg('string', max_n = NA, note = 'Colors, as R names them (see grDevices::colors()) or "#RRGGBB".')
# ... that can also be named, by what each is the color of.
COLS_BY_NAME <- arg('string', max_n = NA, forms = c('string', 'list'), note = COLS$note)
# A continuous scale's colours: a gradient by name (list_gradients(); its
# choices carry `kind` and `colors`, for a menu with previews), or, from R,
# colours of one's own.
GRADIENT <- arg('choice', from = 'gradients',
                null = 'The plot\'s default gradient.',
                note = 'A gradient of list_gradients(), by name ("-" before it reverses it, in R), or colours of one\'s own (in R).')
LEGEND   <- arg('choice', choices = c('right', 'bottom'), forms = c('choice', 'logical'),
                null = 'No legend.', note = 'Outside the plot: on the right, or below it.')
PCH      <- arg('integer', max_n = NA, forms = c('integer', 'string'))
OBJ      <- arg('object', r_only = TRUE)
# predict()'s covariates of new samples: tables of them, no names of columns.
NEW_DATA  <- arg('metadata', r_only = TRUE, null = 'None: a fit without covariates needs none.')
NEW_GIVEN <- NEW_DATA
RESULT   <- arg('result', r_only = TRUE)
TABLE    <- arg('table', r_only = TRUE)
DIST     <- arg('dist', r_only = TRUE)
FUN      <- arg('function', r_only = TRUE)
ALPHA_VALUES <- arg('alpha', r_only = TRUE)
CORR     <- arg('choice', choices = c('pearson', 'spearman', 'kendall'))
LINKAGE  <- c('average', 'complete', 'single', 'ward.D', 'ward.D2', 'mcquitty', 'median', 'centroid')
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
SAMPLES  <- function (class = 'any', ...) arg('samples', class = class, ...)
# nocov end
FEATURES <- arg('features', max_n = NA)
# A second table (`y` of cross_assoc(), halla() and coinertia()): numeric
# columns of `data` by name, which a web form can give, or, from R, a table.
SECOND_TABLE <- arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'values', 'table', 'counts'),
                    note = 'Numeric columns of `data`; or, from R, a table of the same samples.')
FEATURE1 <- arg('features', max_n = 1)
# The control samples: a value of `groups` (dysbiosis_score(); also
# percentile_norm()'s, item 114). PARAM_SPECS' `control` is a level of
# `treatment` (principal_response_curves()).
CONTROL_OF_GROUPS <- arg('levels', of = 'groups', max_n = 1, note = 'The value of `groups` that marks the control samples.')



#------------------------------------------------------------------------------
# One spec per argument name.
#------------------------------------------------------------------------------
PARAM_SPECS <- list(

  # The inputs: R objects, which a front end supplies itself.
  counts       = arg('counts', r_only = TRUE),
  dm           = DIST,
  taxa_dm      = DIST,
  tree         = arg('tree', r_only = TRUE),
  ord          = arg('ordination', r_only = TRUE),
  target       = arg('ordination', r_only = TRUE),
  fit          = RESULT,
  net          = RESULT,
  data         = arg('metadata', r_only = TRUE),
  '...'        = arg('dots', r_only = TRUE),
  pool         = arg('counts', r_only = TRUE),
  bias_counts  = arg('counts', r_only = TRUE),
  beta_nti     = DIST,
  rc_bray      = DIST,
  breadth      = arg('object', r_only = TRUE, forms = c('result', 'values')),
  space        = arg('object', r_only = TRUE, forms = c('matrix', 'dist', 'columns')),
  basis        = arg('object', r_only = TRUE, forms = c('matrix', 'tree')),
  centroids    = arg('table', r_only = TRUE),
  pi           = arg('table', r_only = TRUE),
  patterns     = arg('list', r_only = TRUE),
  nodes        = arg('integer', min = 1, max_n = NA),
  layout       = arg('table', r_only = TRUE),
  assoc_args   = arg('list', r_only = TRUE),
  network_args = arg('list', r_only = TRUE),
  newick       = arg('string', r_only = TRUE, note = 'A file path, URL or Newick string.'),
  file         = arg('string', r_only = TRUE),
  matrix       = arg('string', r_only = TRUE, note = 'The name of a matrix in `file`.'),
  sparse       = LGL,
  verify       = LGL,
  tips         = arg('string', max_n = NA, r_only = TRUE, forms = c('string', 'table'),
                     note = 'Tip labels, or a count table whose feature names are the labels.'),
  taxonomy     = arg('object', r_only = TRUE, forms = c('table', 'string', 'logical')),
  values       = arg('object', r_only = TRUE),
  init         = arg('choice', choices = c('pcoa', 'random'), forms = c('choice', 'matrix')),
  prior        = arg('number', min = 0, exclusive_min = TRUE, max_n = NA),
  resources    = arg('number', min = 0, exclusive_min = TRUE, max_n = NA),
  totals       = arg('number', min = 0, exclusive_min = TRUE, max_n = NA),

  # Settings every function shares.
  cpus         = arg('integer', min = 1, r_only = TRUE, default_note = 'All the cores the process may use (n_cpus()).'),
  seed         = arg('integer', min = -2147483647, max = 2147483647),
  margin       = arg('choice', choices = c(1L, 2L)),
  norm         = arg('choice', from = 'norms'),
  y_norm       = arg('choice', from = 'norms'),
  pseudocount  = POS,
  pairs        = arg('integer', min = 1, max_n = NA, forms = c('integer', 'logical', 'function'), note = 'Indices of the pairs of samples, a logical vector with one value per pair, or a function of two sample indices.'),
  clust        = arg('choice', choices = c(LINKAGE, 'pcoa'), forms = c('choice', 'logical'), note = 'FALSE (or NULL) keeps the input order.'),
  digits       = arg('integer', min = 0, max = 10),
  alpha        = PROB_OPEN,
  p_adjust     = arg('choice', choices = stats::p.adjust.methods),
  conf_level   = PROB_OPEN,
  conf_threshold = PROB,
  permutations = arg('integer', min = 0, forms = c('integer', 'matrix')),
  strata       = SAMPLES('categorical', null = 'Permute freely.'),
  pairwise     = LGL,
  # R/split.r: run within each level of a column.
  split        = SAMPLES('categorical', note = 'A column that the call uses nowhere else (not in `groups`, `strata`, `subjects`, `formula` or the like).'),
  split_adjust = arg('choice', choices = FORMALS, when = list(when_set('split'))),
  level        = arg('string', forms = c('string', 'integer'), note = 'A level of the result\'s split, by name or number.'),
  reml         = LGL,
  statistic    = CHOICE,
  alternative  = arg('choice', choices = c('two.sided', 'less', 'greater')),
  tol          = POS,
  max_iters    = INT1,
  max_power_iters = INT1,
  n_starts     = INT0,
  n_axes       = INT1,
  n_segments   = arg('integer', min = 10, max = 46),
  n_rescales   = arg('integer', min = 0, max = 20),
  downweight   = LGL,
  axes         = arg('integer', min = 1, max_n = NA, forms = c('integer', 'string')),
  axis         = INT1,
  n_draws      = INT1,
  n_bootstraps = INT1,
  n_folds      = INT0,
  folds        = SAMPLES('any', forms = c('values', 'string')),
  n_repeats    = INT1,
  n_lambdas    = INT1,
  lambda       = arg('number', min = 0, max_n = NA),
  lambda_min_ratio = PROB_OPEN,
  n_neighbors  = INT1,
  times        = INT1,
  depth        = INT1,
  depths       = arg('integer', min = 1, max_n = NA),
  n_depths     = INT2,
  max_depth    = INT1,
  max_distance = arg('number', min = 0, note = 'In the units of the tree\'s branch lengths (or `taxa_dm`).'),
  coverage     = arg('number', min = 0, max = 1, exclusive_min = TRUE),
  q            = arg('number', min = 0),
  theta        = PROB,
  scale        = LGL,
  standardize  = LGL,
  filter       = LGL,
  sd           = LGL,
  bias_corrected = LGL,
  average      = arg('choice', choices = c('mean', 'median')),
  cutoff       = INT1,
  weighted     = LGL,
  index        = CHOICE,
  test         = arg('choice', from = 'alpha_tests'),
  method       = CORR,
  metric       = arg('choice', from = 'metrics:beta'),
  type         = CHOICE,
  measure      = arg('choice', choices = c('ber', 'overall')),
  null_model   = CHOICE,
  shape        = CHOICE,
  loss         = CHOICE,

  # The model of the samples.
  groups       = SAMPLES('categorical'),
  given        = arg('columns', class = 'any', max_n = NA),
  formula      = arg('model', model = list(random = 'none', condition = FALSE, splines = FALSE)),
  term         = arg('string', note = 'A variable of `formula` (a column of `data`).'),
  contrast     = arg('levels', of = 'groups', max_n = 2),
  subjects     = SAMPLES('categorical'),
  states       = SAMPLES('numeric'),
  batch        = SAMPLES('categorical'),
  neg          = SAMPLES('categorical', note = 'TRUE for a negative control, FALSE for a true sample.'),
  conc         = SAMPLES('numeric'),
  load         = SAMPLES('numeric'),
  load_sd      = SAMPLES('numeric', forms = c('number', 'values', 'string')),
  sources      = SAMPLES('categorical', note = 'NA marks a sink.'),
  treatment    = SAMPLES('categorical'),
  time         = SAMPLES('categorical'),
  plots        = SAMPLES('categorical'),
  subgroups    = SAMPLES('categorical'),
  control      = arg('levels', of = 'treatment', max_n = 1),
  baseline     = arg('number', note = 'One of the values of `states`.'),
  ref_batch    = arg('levels', of = 'batch', max_n = 1),
  annotations  = arg('columns', class = 'any', max_n = NA, forms = c('columns', 'table')),
  reduced      = arg('model', model = list(random = 'none', condition = FALSE, splines = FALSE)),
  covariate    = arg('string', note = 'As named in the result\'s `covariate` column.'),

  # Features.
  numerator    = FEATURES,
  denominator  = FEATURES,
  features     = FEATURES,
  feature      = arg('features', max_n = 1, forms = c('string', 'integer')),
  parts        = arg('features', max_n = 3, forms = c('features', 'list')),
  links        = FEATURES,
  feature_groups = arg('rank', note = 'From R, also a vector with one value per feature.'),
  sets         = arg('column_sets', max_n = 4),

  # Listers and matchers.
  val          = CHOICE,
  nm           = arg('choice', choices = FORMALS, null = TRUE, note = 'NA for no names.'),
  div          = arg('choice', choices = c('alpha', 'beta')),
  phylo        = LGL,
  int_only     = LGL,
  true_metric  = LGL,
  kind         = arg('choice', choices = c('scaling', 'presence', 'log_ratio', 'size_factor', 'none')),
  wrapper      = arg('choice', from = 'wrappers'),
  n            = INT1,
  fn           = arg('string', note = 'A name from `names(mieco_schema())`.'),
  args         = arg('list', r_only = TRUE),
  supplies     = arg('string', max_n = NA, note = 'Names of arguments that the caller gives the function itself.'),
  keys         = arg('string', max_n = NA, note = 'Keys of list_references().'),

  # Plots.
  legend       = LEGEND,
  col       = COLS,
  pch          = PCH,
  labels       = arg('integer', min = 0, forms = c('integer', 'logical')),
  key          = LGL,
  n_blocks     = INT1,
  mask         = LGL,
  dots         = LGL,
  n_features   = INT1,
  group        = arg('string', max_n = NA, forms = c('string', 'integer')),
  samples      = arg('string', max_n = NA, forms = c('string', 'integer')),
  horiz        = LGL,
  limits       = LGL,
  spaghetti    = LGL,
  curved       = LGL,
  isolated     = LGL,
  ellipses     = arg('choice', choices = c('none', 'confidence', 'prediction', 'data', 'data_t', 'sd', 'se', 'ehull')),
  hulls        = LGL,
  n_levels     = INT1,
  spiders      = arg('choice', choices = c('centroid', 'median'), forms = c('logical', 'choice')),
  fill         = arg('number', min = 0, max = 1, forms = c('number', 'logical'), note = 'An opacity; `TRUE` is 0.25 and `FALSE` is 0.'),
  scaling      = arg('choice', choices = c('sites', 'species', 'symmetric')),
  add          = LGL,
  biplot       = LGL,
  blocks       = arg('string', max_n = NA, forms = c('string', 'integer')),
  ci           = NUM0,
  coords       = arg('object', r_only = TRUE, forms = c('table', 'columns')),
  estimators   = arg('string', max_n = NA),
  mems         = arg('string', max_n = NA, forms = c('string', 'integer')),
  model        = CHOICE,
  n_bars       = INT1,
  n_intersections = INT1,
  n_patterns   = INT1,
  n_taxa       = INT1,
  n_pairs      = INT1,
  n_x          = INT1,
  n_y          = INT1,
  order_by     = CHOICE,
  p_max        = PROB,
  parameter    = arg('choice', choices = unique(DA_SETTINGS$setting), note = 'One of the settings varied: `names(attr(x, "settings"))`.'),
  shrunk       = LGL,
  species      = INT0,
  stars        = arg('number', min = 0, max = 1, exclusive_min = TRUE, max_n = NA),
  which        = arg('choice', choices = FORMALS, max_n = 3),
  grid         = LGL,
  center       = LGL,
  heatmap      = LGL,
  dendrogram   = LGL,
  cell_values  = LGL,
  group_means  = LGL,
  other        = LGL,
  value        = arg('choice', choices = c('table', 'logical', 'names')),
  col_scale    = arg('choice', choices = c('log', 'sqrt', 'linear')),
  x_max        = POS,
  x_scale      = arg('choice', choices = c('linear', 'log', 'sqrt')),
  rank         = arg('choice', choices = c('mean', 'median', 'max', 'prevalence')),
  n_feature_groups = INT1,
  models       = LGL,
  log          = LGL,
  clade_labels = arg('integer', min = 1, max_n = NA),
  node_labels  = INT0,
  edge_labels  = LGL,
  root         = CHOICE,
  loadings     = arg('integer', min = 0, forms = c('integer', 'logical')),

  # One-off settings, by name.
  abundance    = LGL,
  abundance_trend = LGL,
  adjust       = LGL,
  adjusted     = LGL,
  alpha1       = NUM0,
  alpha2       = POS,
  analysis_method = arg('choice', choices = 'lm'),
  analytic     = LGL,
  at           = arg('number', max_n = NA, forms = c('number', 'list')),
  augment      = LGL,
  autocor      = arg('choice', choices = c('positive', 'negative', 'non-null', 'all')),
  backward     = LGL,
  bandwidth    = POS,
  batch_combine = CHOICE,
  beta         = POS,
  bias_adjust  = LGL,
  boot_fraction = arg('number', min = 0, max = 1, exclusive_min = TRUE),
  breaks       = arg('number', max_n = NA),
  by           = CHOICE,
  ch           = CHOICE,
  chisquare    = LGL,
  class_weight = arg('choice', choices = c('balanced', 'balanced_subsample'), forms = c('choice', 'values')),
  clusters     = arg('choice', choices = c('greedy', 'none')),
  combinations = arg('string', max_n = NA, forms = c('string', 'integer')),
  conditioned  = LGL,
  cooks        = LGL,
  corr_cut     = arg('number', min = 0, max = 1, exclusive_max = TRUE),
  correction   = arg('choice', choices = c('none', 'lingoes', 'cailliez')),
  criterion    = CHOICE,
  crossed      = LGL,
  css_offset   = LGL,
  delta        = arg('number', min = 0, max = 0.5, exclusive_min = TRUE, exclusive_max = TRUE),
  design       = arg('number', min = 0, max = 1, forms = c('number', 'string', 'matrix'), note = '"full" (1) or "null" (0) are accepted too.'),
  detect_rate  = PROB_OPEN,
  detection    = NUM0,
  detections   = arg('number', min = 0, max_n = NA),
  df           = arg('choice', choices = c('hmp', 'test')),
  df_method    = arg('choice', choices = c('modified', 'default')),
  dilate       = LGL,
  distances    = LGL,
  drop         = LGL,
  early_exaggeration = POS,
  effect_size  = NUM0,
  epsilon      = arg('number', min = 0, exclusive_min = TRUE, forms = c('number', 'choice'), choices = 'bgh'),
  eta          = POS,
  exclusion_threshold = arg('number', min = 0, note = 'Above 1, no pair is excluded.'),
  family       = arg('choice', choices = c('gaussian', 'binomial')),
  fit_type     = arg('choice', choices = c('parametric', 'mean')),
  fp_ratio     = POS,
  frac         = PROB_OPEN,
  fractions    = arg('number', min = 0, max = 1, max_n = NA),
  gamma        = arg('choice', choices = c('jack1', 'jack2', 'chao2', 'boot', 'ice')),
  global_test  = LGL,
  gradient     = arg('choice', choices = c('auto', 'exact', 'barnes_hut')),
  hub_quantile = PROB,
  hubs         = arg('choice', choices = c('degree', 'betweenness', 'closeness', 'eigenvector'), max_n = 4),
  ilr_weights  = arg('choice', choices = c('uniform', 'blw', 'blw.sqrt', 'mean.descendants'), forms = c('choice', 'values')),
  importance   = arg('choice', choices = c('impurity', 'permutation', 'both')),
  incidence    = LGL,
  independent_filter = LGL,
  interpolate  = LGL,
  keep_forest  = LGL,
  keep_gam     = LGL,
  kernel       = arg('choice', choices = c('gaussian', 'adaptive', 'umap')),
  l1_ratio     = PROB,
  lambda_quantile = arg('choice', choices = c('2p/n', '2p/logn')),
  lda_threshold = arg('number', note = 'A negative value reports every feature that passes the tests.'),
  learning_rate = POS,
  lengths      = arg('choice', choices = c('hops', 'distance')),
  lfc_threshold = NUM0,
  libsize      = LGL,
  local_connectivity = POS,
  logistic_lasso = LGL,
  loo          = LGL,
  environments = LGL,
  matrix_norm  = arg('choice', choices = c('frobenius', 'nuclear')),
  max_bias_corr = arg('number', min = 0, note = '`Inf` turns the filter off.'),
  max_exclusions = INT0,
  max_features = arg('number', min = 0, exclusive_min = TRUE, max_n = NA, forms = c('number', 'choice'), choices = c('sqrt', 'log2', 'all')),
  max_instability = arg('number', min = 0, max = 1, exclusive_min = TRUE),
  max_order    = INT1,
  max_pcoa_axes = INT1,
  max_samples  = arg('number', min = 0, exclusive_min = TRUE),
  max_vars     = INT1,
  mean_only    = LGL,
  median_comparison_abundance = LGL,
  median_comparison_abundance_threshold = NUM0,
  median_comparison_prevalence = LGL,
  median_comparison_prevalence_threshold = NUM0,
  min_abundance = arg('number', note = 'A negative value counts zeros as present.'),
  min_depth    = INT0,
  min_dist     = NUM0,
  min_feature_count = NUM0,
  min_feature_frequency = arg('number', min = 0, max = 100),
  min_order    = INT1,
  min_purity   = PROB,
  min_reliability = PROB,
  min_split    = INT1,
  min_prevalence = PROB,
  min_bin_size = INT1,
  min_controls = INT1,
  min_replicates = INT1,
  min_sample_count = NUM0,
  min_samples  = arg('integer', min = 3),
  fnr          = arg('number', min = 0, max = 1, exclusive_max = TRUE),
  rank_by      = arg('choice', choices = c('best', 'average')),
  gini_tolerance = arg('number', min = 0),
  linkage      = arg('choice', choices = c('average', 'complete', 'single', 'weighted')),
  max_freq     = arg('number', min = 0, max = 1, exclusive_min = TRUE),
  min_samples_leaf = arg('integer', min = 1, max_n = NA),
  min_samples_split = INT2,
  min_sites    = INT1,
  min_subgroup = INT0,
  min_variance = arg('number', note = 'A negative value keeps constant features.'),
  mn_ratio     = NUM0,
  mu           = NUM,
  n_burnin     = INT0,
  n_classes    = INT1,
  n_epochs     = INT1,
  n_iters      = arg('integer', min = 1, max_n = 3),
  n_orthogonal = INT0,
  n_pcoa_axes  = INT1,
  n_restarts   = INT1,
  n_samples    = arg('integer', min = 4, max_n = 2),
  n_shrink_features = INT1,
  n_sites      = INT2,
  n_splits     = INT1,
  n_subsamples = INT2,
  n_swaps      = INT0,
  n_test_samples = INT0,
  n_thresholds = INT1,
  n_trees      = INT1,
  n_types      = arg('integer', min = 1, max_n = NA),
  na.rm        = LGL,
  natural_connectivity = LGL,
  neg_lb       = LGL,
  negative     = LGL,
  permute      = CHOICE,
  change_point = CHOICE,
  negative_sample_rate = POS,
  node_counts  = LGL,
  nti_threshold = NUM0,
  nu           = POS,
  omnibus      = arg('choice', choices = c('permutation', 'cauchy')),
  one_against_one = LGL,
  order        = LGL,
  outlier_pct  = arg('number', min = 0, max = 1, exclusive_max = TRUE),
  p_method     = arg('choice', choices = c('davies', 'liu', 'moment', 'permutation')),
  parametric   = LGL,
  part_weights = arg('choice', choices = c('uniform', 'gm.counts', 'enorm', 'anorm', 'enorm.x.gm.counts', 'anorm.x.gm.counts'), forms = c('choice', 'values')),
  perplexity   = POS,
  persistence  = PROB,
  posthoc      = arg('choice', choices = c('dunn', 'kruskal')),
  power        = PROB_OPEN,
  prediction   = arg('choice', choices = c('max', 'centroids', 'mahalanobis')),
  prevalence   = PROB,
  prevalences  = arg('number', min = 0, max = 1, max_n = NA),
  progressive  = LGL,
  quantile     = PROB,
  quantile_type = arg('choice', choices = c('standard', 'lasso', 'composite')),
  radius       = NUM0,
  units        = arg('choice', choices = c('km', 'm')),
  rc_threshold = arg('number', min = 0, note = 'Above 1, no pair is assigned to dispersal or homogenizing dispersal.'),
  ref_rate     = PROB_OPEN,
  refit_outliers = LGL,
  removal      = arg('choice', choices = c('random', 'degree', 'betweenness', 'keystone')),
  replace      = LGL,
  replicates   = arg('choice', choices = c('error', 'drop', 'random')),
  repulsion_strength = NUM0,
  rfe          = LGL,
  rfe_folds    = arg('integer', min = 2, max = 63),
  rfe_step     = POS,
  robust       = LGL,
  role_cutoffs = arg('number', max_n = 2),
  rule         = arg('choice', choices = c('or', 'and')),
  same_subgroups = LGL,
  scale_model  = CHOICE,
  scale_sd     = NUM0,
  se_type      = CHOICE,
  select       = CHOICE,
  sensitivity  = arg('logical', forms = c('logical', 'number'), min = 0, exclusive_min = TRUE, max_n = NA),
  set_op_mix_ratio = PROB,
  shrink       = LGL,
  shrink_disp  = LGL,
  shrink_positive = LGL,
  shrink_zero  = LGL,
  sig_test     = arg('choice', choices = c('anova', 'kruskal')),
  sign         = arg('choice', choices = c('signed', 'unsigned', 'positive')),
  simple_match = LGL,
  sink_depth   = INT1,
  sizes        = arg('integer', min = 2, max_n = NA, forms = c('integer', 'matrix')),
  small_random_effects = LGL,
  small_sample = LGL,
  span         = arg('number', min = 0, max = 1, exclusive_min = TRUE),
  spread       = POS,
  style        = arg('choice', choices = c('row', 'binary', 'variance', 'none')),
  subsample_size = INT2,
  subtract_median = LGL,
  symmetric    = LGL,
  t            = NUM0,
  tau          = PROB_OPEN,
  taus         = arg('number', min = 0, max = 1, exclusive_min = TRUE, exclusive_max = TRUE, max_n = NA),
  test_permutations = arg('integer', min = 0, forms = c('integer', 'matrix')),
  test_samples = SAMPLES('categorical', forms = c('string', 'values'),
                         note = 'A column of `data` holding "train" or "test" for each sample; from R, also the test samples\' names, or a logical vector over the samples used.'),
  test_size    = arg('number', min = 0, max = 1, exclusive_max = TRUE),
  thin         = INT1,
  threshold    = PROB,
  ties         = arg('choice', choices = c('primary', 'secondary')),
  total        = POS,
  transform    = arg('choice', choices = c('log', 'logit', 'ast', 'none')),
  trend        = LGL,
  underscores  = LGL,
  var_equal    = LGL,
  var_quantile = PROB,
  vote         = arg('choice', choices = c('weighted', 'majority')),
  warn         = LGL,
  warn_prevalence = LGL,
  wbinary      = LGL,
  weighted_degree = LGL,
  weights      = arg('choice', choices = c('n', 'n-1', 'n(n-1)')),
  wilcoxon     = LGL,
  wilcoxon_alpha = PROB_OPEN,
  winsorize    = arg('number', min = 0, max = 1, max_n = 2),
  zero_handling = arg('choice', choices = c('adaptive', 'pseudocount', 'imputation')),
  zero_inflation = LGL,
  zeros        = arg('choice', from = 'zero_replacements')
)



#------------------------------------------------------------------------------
# Per-function overrides: what a function's argument means or accepts
# beyond its name's spec. A spec with a `type` replaces the name's; one
# without changes the fields it gives.
#------------------------------------------------------------------------------

MODEL_PLAIN     <- list(random = 'none', condition = FALSE, splines = FALSE)
MODEL_CONDITION <- list(random = 'none', condition = TRUE,  splines = FALSE)
MODEL_INTERCEPT <- list(random = 'intercept', condition = FALSE, splines = FALSE)
MODEL_SLOPES    <- list(random = 'slopes', condition = FALSE, splines = TRUE)
# alpha_gam(): mgcv's smooth terms, and random effects as its smooths.
MODEL_GAM       <- list(random = 'intercept', condition = FALSE, splines = TRUE, smooths = TRUE)

# nocov start: run when the package is built, to make the schema's tables (before covr traces)
model_arg <- function (model, ...) arg('model', model = model, ...)
# For a `formula` that, not given, stands for the columns of `data` that can
# say something about the samples (columns_informing()): `class` 'numeric' for
# those alone, and `except` the argument that names a column used otherwise.
DEFAULT_COLUMNS <- function (except = NULL, class = 'any')
  arg('columns', class = class, except = except, min_values = 2L, min_mean_per_level = 2L)[-1L]
# nocov end

# Parameters shared by the methods of the result types below.
x_alpha  <- list(x = ALPHA_VALUES)
# The stratified Wilcoxon tests (alpha_wilcoxon(), da_wilcoxon()).
WILCOX_STRATA <- list(
  strata        = list(null = 'Unstratified: the groups are compared over all samples.'),
  strata_method = arg('choice', choices = FORMALS, when = list(when_set('strata'))) )
x_result <- list(x = RESULT)
# plot_venn()'s: `shape` and `loss` of the proportional layout alone.
VENN_ARGS <- list(
  layout = CHOICE,
  shape  = arg('choice', choices = FORMALS, when = list(when_is('layout', 'proportional'))),
  loss   = arg('choice', choices = FORMALS, when = list(when_is('layout', 'proportional'))) )

FN_PARAMS <- list(

  # Wrappers: their selectors read the registries, and `...` goes to the
  # chosen method's function.
  alpha_div          = list(metric = arg('choice', from = 'metrics:alpha')),
  alpha_div_rarefied = list(metric = arg('choice', from = 'metrics:alpha')),
  beta_div           = list(
    alpha = arg('number', min = 0, max = 1, when = list(when_is('metric', 'generalized_unifrac'))),
    power = arg('number', min = 0, exclusive_min = TRUE, when = list(when_is('metric', 'minkowski'))) ),
  beta_div_rarefied  = list(
    average = arg('choice', choices = c('mean', 'median', 'medoid')),
    alpha = arg('number', min = 0, max = 1, when = list(when_is('metric', 'generalized_unifrac'))),
    power = arg('number', min = 0, exclusive_min = TRUE, when = list(when_is('metric', 'minkowski'))) ),
  minkowski          = list(power = POS),
  normalize          = list(norm = arg('choice', from = 'norms')),
  write_biom         = list(format = arg('choice', choices = FORMALS)),
  replace_zeros      = list(method = arg('choice', from = 'zero_replacements'), '...' = arg('dots', to = 'method')),
  batch_correct      = list(method = arg('choice', from = 'batch_corrections'), '...' = arg('dots', to = 'method'),
                            formula = c(model_arg(MODEL_PLAIN), list(when = list(when_not('method', 'percentile_norm'))))),
  feature_assoc      = list(method = arg('choice', from = 'feature_assocs'), '...' = arg('dots', to = 'method')),
  dist_ord           = list(method = arg('choice', from = 'dist_ords'), '...' = arg('dots', to = 'method'),
                            groups = SAMPLES('any', max_n = NA), formula = model_arg(MODEL_CONDITION)),
  count_ord          = list(method = arg('choice', from = 'count_ords'), '...' = arg('dots', to = 'method'),
                            groups = SAMPLES('any', max_n = NA), formula = model_arg(MODEL_CONDITION)),
  dist_test          = list(test = arg('choice', from = 'dist_tests'), '...' = arg('dots', to = 'test'),
                            groups = SAMPLES('any', max_n = NA), formula = model_arg(MODEL_CONDITION)),
  alpha_test         = list(x = ALPHA_VALUES, test = arg('choice', from = 'alpha_tests'), '...' = arg('dots', to = 'test'),
                            groups = SAMPLES('any', max_n = NA), formula = model_arg(c(MODEL_SLOPES, smooths = TRUE))),
  da_test            = list(test = arg('choice', from = 'da_tests'), '...' = arg('dots', to = 'test'),
                            groups = SAMPLES('any', max_n = NA), formula = model_arg(MODEL_SLOPES)),
  # The methods with settings to vary (DA_SETTINGS), in the registry's order.
  # Its `...` is the base run: da_test()'s arguments after `test` too.
  da_sensitivity     = list(test = arg('choice', from = 'da_tests', subset = unique(DA_SETTINGS$id)),
                            '...' = arg('dots', to = 'test', vary = TRUE, via = 'da_test')),
  rarefaction_curve  = list(metric = arg('choice', from = 'metrics:alpha', max_n = NA)),

  # Listers and matchers.
  list_alpha_tests   = list(groups = arg('choice', choices = c('categorical', 'numeric'))),
  list_dist_tests    = list(groups = arg('choice', choices = c('categorical', 'numeric'))),
  match_dist_test    = list(test = STR, groups = arg('choice', choices = c('categorical', 'numeric'))),
  match_alpha_test   = list(test = STR),
  match_da_test      = list(test = STR),
  match_metric       = list(metric = STR),
  match_norm         = list(norm = STR),
  match_count_ord    = list(method = STR),
  match_dist_ord     = list(method = STR),
  match_feature_assoc = list(method = STR),
  match_zero_replacement = list(method = STR),
  match_batch_correction = list(method = STR),
  blas_threads       = list(n = arg('integer', min = 1, r_only = TRUE)),
  mieco_cli          = list(args = arg('string', max_n = NA, r_only = TRUE, note = 'The words of a command.')),
  mieco_check        = list(labels = arg('list', r_only = TRUE, note = 'Labels for the messages, by argument.'),
                            kind = arg('string', max_n = NA, forms = c('string', 'result'),
                                          note = 'The kinds of the result to draw (attr(x, ".mieco")$kind), or the result.')),
  mieco_resolve      = list(labels = arg('list', r_only = TRUE, note = 'Labels for the messages, by argument.'),
                            kind = arg('string', max_n = NA, forms = c('string', 'result'),
                                          note = 'The kinds of the result to draw (attr(x, ".mieco")$kind), or the result.')),
  result_parts       = list(x = RESULT),
  split_level        = list(x = RESULT),
  is_mieco           = list(x = OBJ, kind = arg('string', max_n = NA, note = 'A kind, as ?mieco_kinds lists them.')),
  methods_text       = list(x = RESULT, format = CHOICE),
  write_result       = list(x = OBJ),
  save_plot          = list(x = RESULT, type = arg('string', note = 'One of the result\'s plots: attr(x, ".mieco")$plots.'),
                            width = POS, height = POS, dpi = arg('number', min = 1),
                            format = arg('choice', choices = c('pdf', 'png', 'svg'))),

  # Alpha diversity tests and their kin.
  alpha_wilcoxon     = c(x_alpha, WILCOX_STRATA),
  alpha_kruskal      = x_alpha,
  alpha_ttest        = x_alpha,
  alpha_cor          = list(x = ALPHA_VALUES, groups = SAMPLES('numeric'), method = arg('choice', choices = c('spearman', 'pearson'))),
  alpha_lm           = list(x = ALPHA_VALUES, groups = SAMPLES('any'), formula = model_arg(MODEL_SLOPES),
                            by = arg('choice', choices = c('margin', 'terms', 'joint', 'overall', 'onedf', 'random')),
                            trend = arg('columns', class = 'numeric', max_n = 1)),
  alpha_gam          = list(x = ALPHA_VALUES, groups = SAMPLES('any'), formula = model_arg(MODEL_GAM),
                            family = arg('choice', choices = c('gaussian', 'gamma', 'beta', 'poisson', 'nb')),
                            method = arg('choice', choices = c('REML', 'ML', 'GCV.Cp')),
                            select = LGL, gamma = POS),
  alpha_clme         = list(x = ALPHA_VALUES, groups = SAMPLES('any', note = 'A factor (its levels in the order to test) or numeric (its sorted values).'),
                            formula = model_arg(list(random = 'intercept', condition = FALSE, splines = TRUE)),
                            term = arg('string', note = 'A variable of `formula` (a column of `data`): a factor, its levels in the order to test, or numeric (its sorted values).'),
                            patterns = arg('choice', choices = c('increasing', 'decreasing', 'umbrella', 'valley', 'tree', 'tree_decreasing'),
                                           max_n = NA, forms = c('choice', 'matrix', 'list'),
                                           note = 'Several: the one with the largest statistic is tested, each bootstrap sample taking its own largest. From R, also constraint matrices (a column per level; each row one 1, the larger level, and one -1).'),
                            nodes = arg('levels', of = 'groups', max_n = NA, forms = c('levels', 'integer'), min = 1,
                                        note = 'Levels of the term of interest, by name or number: the peak of an umbrella, the lowest level of a valley, the root of a tree.'),
                            n_bootstraps = arg('integer', min = 1, max = 1e5)),
  backward_select    = list(
    x = ALPHA_VALUES, formula = model_arg(MODEL_SLOPES),
    statistic = arg('choice', choices = FORMALS, when = list(when_is('criterion', 'p_value'))),
    alpha = arg('number', min = 0, max = 1, exclusive_min = TRUE, when = list(when_is('criterion', 'p_value'))),
    alpha_random = arg('number', min = 0, max = 1, exclusive_min = TRUE,
                       null = 'The random term is kept (still tested).'),
    keep = arg('string', max_n = NA, null = 'Every fixed term can be dropped.',
               note = 'Fixed terms of `formula`, as its term labels (`"a:b"`).') ),
  alpha_power        = list(x = ALPHA_VALUES, power = PROB_OPEN,
                            test = arg('choice', from = 'alpha_tests', subset = c('alpha_ttest', 'alpha_wilcoxon', 'alpha_kruskal', 'alpha_lm'))),
  alpha_table        = x_result,
  pairwise_letters   = list(
    x        = arg('object', r_only = TRUE, forms = c('result', 'list', 'table', 'matrix', 'values'),
                   note = 'A result with pairwise comparisons (or a list of them), a table of pairs, a matrix of p-values, or p-values named "a-b".'),
    column   = arg('string', null = 'p_adjusted, else p_value.', note = 'A column of the table of pairs.'),
    order_by = arg('choice', choices = c('mean', 'median'), forms = c('choice', 'string', 'values'),
                   null = 'The groups\' own order.', note = 'Or group names, or values named by group.'),
    decreasing = LGL, sweep = LGL ),
  subject_summary    = list(x = ALPHA_VALUES, measure = arg('choice', choices = c('mean', 'slope', 'auc', 'change'))),

  # Differential abundance.
  da_table           = x_result,
  da_wilcoxon        = c(WILCOX_STRATA, list(gfc_probs = arg('number', min = 0, max = 1, max_n = NA))),
  da_lm              = list(groups = SAMPLES('any'), formula = model_arg(MODEL_SLOPES),
                            by = arg('choice', choices = c('onedf', 'margin', 'terms', 'joint', 'overall', 'random')),
                            trend = arg('columns', class = 'numeric', max_n = 1)),
  ancombc            = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  ancombc2           = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  ancombc_global     = list(groups = arg('string', note = 'A main-effect term of the fit\'s formula.')),
  ancombc_pairwise   = list(groups = arg('string', note = 'A main-effect term of the fit\'s formula.')),
  ancombc_dunnett    = list(groups = arg('string', note = 'A main-effect term of the fit\'s formula.')),
  ancombc_trend      = list(groups = arg('string', note = 'A main-effect term of the fit\'s formula.')),
  ancom              = list(theta = PROB_OPEN),
  dirmult_lm         = list(groups = SAMPLES('any'), formula = model_arg(MODEL_INTERCEPT)),
  linda              = list(groups = SAMPLES('any'), formula = model_arg(MODEL_INTERCEPT)),
  maaslin2           = list(groups = SAMPLES('any'), formula = model_arg(MODEL_INTERCEPT)),
  maaslin3           = list(groups = SAMPLES('any'), formula = model_arg(MODEL_INTERCEPT),
                            transform = arg('choice', choices = c('log', 'none'))),
  fastancom          = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  deseq2             = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN),
                            shrink = arg('choice', choices = c('none', 'apeglm')),
                            alternative = arg('choice', choices = c('two.sided', 'equivalence', 'greater', 'less'))),
  deseq2_lrt         = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN),
                            shrink = arg('choice', choices = c('none', 'apeglm'))),
  edger              = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  edger_lrt          = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  limma              = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  limma_voom         = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  metagenomeseq_zig  = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  corncob            = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN),
                            phi_formula = model_arg(MODEL_PLAIN, null = 'The abundance model, `formula`.'),
                            lrt = LGL, variability = LGL,
                            n_draws = arg('integer', min = 0),
                            seed = arg('integer', min = -2147483647, max = 2147483647,
                                       when = list(when_min('n_draws', 0, exclusive = TRUE)))),
  rademu             = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN),
                            subjects = SAMPLES('categorical', null = 'Independent samples.'),
                            penalize = LGL,
                            score_tests = arg('logical', forms = c('logical', 'string', 'table'),
                                              note = 'Slow with many features: a fit of the whole model per test. FALSE: robust Wald tests. From R, also the names of the covariates or terms to test, or a table of pairs to test (`covariate`, `feature`).'),
                            constraint_param = arg('number', min = 0.001, max = 1000),
                            max_iters = arg('integer', min = 1, max = 10000),
                            tol = arg('number', min = 1e-8, max = 1),
                            max_abs_coef = arg('number', min = 10, max = 1000)),
  log_ratio_features = x_result,

  # Distances, ordinations and their tests.
  permanova          = list(groups = SAMPLES('any'), formula = model_arg(MODEL_CONDITION),
                            by = arg('choice', choices = c('overall', 'terms', 'margin', 'onedf'))),
  permdisp           = list(type = arg('choice', choices = c('centroid', 'median'))),
  dbrda              = list(groups = SAMPLES('any'), formula = model_arg(MODEL_CONDITION)),
  capscale           = list(groups = SAMPLES('any'), formula = model_arg(MODEL_CONDITION)),
  rda                = list(groups = SAMPLES('any'), formula = model_arg(MODEL_CONDITION)),
  cca                = list(groups = SAMPLES('any'), formula = model_arg(MODEL_CONDITION)),
  forward_select     = list(x = arg('object', r_only = TRUE, forms = c('dist', 'counts')),
                            formula = model_arg(MODEL_CONDITION, default_columns = DEFAULT_COLUMNS('strata'))),
  varpart            = list(x = arg('object', r_only = TRUE, forms = c('dist', 'counts'))),
  varpart_hierarchical = list(
    x            = arg('object', r_only = TRUE, forms = c('dist', 'counts')),
    sets         = arg('column_sets', min_n = 1, max_n = 20,
                       note = 'A single set is split into one set per column.'),
    permutations = arg('integer', min = 1, forms = c('integer', 'matrix'),
                       when = list(when_is('chisquare', TRUE), when_is('adjusted', TRUE))) ),
  mirkat             = list(groups = SAMPLES('any'), formula = model_arg(MODEL_PLAIN)),
  bioenv             = list(given = DIST, formula = model_arg(MODEL_PLAIN, default_columns = DEFAULT_COLUMNS('given', 'numeric')),
                            metric = arg('choice', choices = c('euclidean', 'mahalanobis', 'manhattan', 'gower'))),
  mantel             = list(y = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'dist'))),
  mantel_partial     = list(y = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'dist')),
                            given = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'dist'))),
  mantel_correlogram = list(y = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'dist', 'table')),
                            cutoff = LGL,
                            alternative = arg('choice', choices = c('sign', 'greater', 'less', 'two.sided')),
                            p_adjust = arg('choice', choices = c(stats::p.adjust.methods, 'sidak'))),
  mantel_regression  = list(formula = model_arg(MODEL_PLAIN), method = arg('choice', choices = c('pearson', 'spearman'))),
  moran_i            = list(x = SAMPLES('numeric')),
  distance_decay     = list(
    space      = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'dist', 'table', 'values'),
                     note = 'Two or more columns: coordinates, whose Euclidean distances are used; one column (or one value per sample): absolute differences, such as of time or depth.'),
    groups     = SAMPLES('categorical', null = 'One fit of every pair of samples.'),
    model      = arg('choice', choices = c('linear', 'exponential', 'power')),
    fit        = arg('choice', choices = c('ols', 'glm'), when = list(when_not('model', 'linear'))),
    log_space  = arg('logical', when = list(when_is('model', 'linear'))),
    similarity = arg('logical', when = list(when_is('model', 'linear'))),
    permutations = arg('integer', min = 0, forms = c('integer', 'matrix'),
                       note = 'A matrix of permutations only without `groups`.'),
    compare    = arg('logical', when = list(when_set('groups'))),
    n_draws    = arg('integer', min = 2, max = 1e7, when = list(when_set('groups'), when_is('compare', TRUE))),
    p_adjust   = arg('choice', choices = stats::p.adjust.methods, when = list(when_set('groups'), when_is('compare', TRUE)))),
  envfit             = list(formula = model_arg(c(MODEL_PLAIN, columns = TRUE), default_columns = DEFAULT_COLUMNS('strata'))),
  phylo_signal       = list(
    formula   = model_arg(c(MODEL_PLAIN, columns = TRUE), note = 'Numeric variables of `data` only: their niche optima are taken.',
                          default_columns = DEFAULT_COLUMNS(class = 'numeric')),
    n_classes = arg('integer', min = 1, forms = c('integer', 'string'), note = '"auto" (or NULL): Sturges\' rule.'),
    p_adjust  = arg('choice', choices = c(stats::p.adjust.methods, 'sidak')),
    permutations = arg('integer', min = 0, forms = c('integer', 'matrix'),
                       note = 'A matrix has one permutation of the taxa used (present in some sample) per row.')),
  stochasticity_ratio = list(
    groups       = SAMPLES('categorical', null = 'One group of all the samples.'),
    metric       = arg('choice', choices = c('jaccard', 'bray'),
                       note = 'With abundances, Ruzicka (jaccard) or 1 - Bray-Curtis (bray); without, Jaccard or Sorensen.'),
    null_model   = arg('choice', choices = c('pf', 'pe', 'ff')),
    abundance_weighted = LGL,
    n_draws      = arg('integer', min = 1, max = 1e5),
    compare      = LGL,
    n_bootstraps = arg('integer', min = 1, max = 1e5, when = list(when_is('compare', TRUE))),
    p_adjust     = arg('choice', choices = stats::p.adjust.methods, when = list(when_set('groups'), when_is('compare', TRUE)))),
  ord_surface        = list(
    y         = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'values')),
    axes      = arg('integer', min = 1, max_n = 2, forms = c('integer', 'string'), note = 'Exactly two axes.'),
    n_knots   = arg('integer', min = 0, max_n = 2, note = '0 or 1: a plane; 2: a quadratic surface; two values (one per axis) only with `isotropic = FALSE`.'),
    family    = arg('choice', choices = c('gaussian', 'binomial', 'poisson', 'Gamma', 'inverse.gaussian', 'quasibinomial', 'quasipoisson', 'nb', 'betar'),
                    forms = c('choice', 'object')),
    method    = CHOICE,
    select    = LGL,
    isotropic = LGL,
    bs        = arg('choice', choices = c('tp', 'ts', 'ds', 'cr', 'cs', 'ps'), note = '"cr", "cs" and "ps" only with `isotropic = FALSE`.'),
    fx        = arg('logical', max_n = 2, note = 'Two values (one per axis) only with `isotropic = FALSE`.'),
    weights   = SAMPLES('numeric', null = 'The ordination\'s own sample weights (cca(), ca(), dca()), else equal weights.'),
    n_grid    = INT2,
    hull      = LGL ),
  diffusion_map      = list(alpha = PROB),
  phate              = list(decay = POS, t = INT1, gamma = arg('number', min = -1, max = 1)),
  tsne               = list(learning_rate = arg('number', min = 0, exclusive_min = TRUE, forms = c('number', 'choice'), choices = 'auto')),
  umap               = list(init = arg('choice', choices = c('spectral', 'pcoa', 'random'), forms = c('choice', 'matrix'))),
  principal_response_curves = list(scaling = arg('choice', choices = c('sites', 'species', 'symmetric'))),
  splsda             = list(n_features = arg('integer', min = 1, max_n = NA)),
  splsda_tune        = list(n_features = arg('integer', min = 1, max_n = NA, forms = c('integer', 'list'))),
  diablo             = list(counts = arg('list', r_only = TRUE), n_features = arg('list', r_only = TRUE),
                            scale = arg('logical', max_n = NA, forms = c('logical', 'list'))),
  diablo_tune        = list(counts = arg('list', r_only = TRUE), n_features = arg('list', r_only = TRUE),
                            scale = arg('logical', max_n = NA, forms = c('logical', 'list'))),
  ctf                = list(states = SAMPLES('any', note = 'Time points, or other conditions: numbers, text or a factor.')),
  rpca_joint         = list(counts = arg('list', r_only = TRUE),
                            shared_names = arg('choice', choices = c('error', 'suffix')),
                            norm = arg('choice', choices = c('rclr', 'none')),
                            n_test_samples = list(when = list(when_null('test_samples'))),
                            min_sample_count = list(when = list(when_is('norm', 'rclr'))),
                            min_feature_count = list(when = list(when_is('norm', 'rclr'))),
                            min_feature_frequency = list(when = list(when_is('norm', 'rclr')))),
  procrustes         = list(ord = arg('object', r_only = TRUE, forms = c('ordination', 'dist')),
                            target = arg('object', r_only = TRUE, forms = c('ordination', 'dist'))),
  procrustes_test    = list(ord = arg('object', r_only = TRUE, forms = c('ordination', 'dist')),
                            target = arg('object', r_only = TRUE, forms = c('ordination', 'dist'))),
  coinertia          = list(
    x        = arg('counts', r_only = TRUE, forms = c('counts', 'table', 'dist', 'ordination'),
                   note = 'Any numeric table, samples in rows (counts, metabolites, environmental variables), a dist object, or an ordination.'),
    y        = arg('columns', class = 'numeric', max_n = NA, forms = c('columns', 'values', 'table', 'counts', 'dist', 'ordination'),
                   note = 'Numeric columns of `data`; or, from R, any of the types `x` may be, of the same samples.'),
    x_method = arg('choice', choices = c('pca', 'pca_scaled', 'ca', 'pcoa'),
                   null = "'pcoa' when `x` is a dist object, 'pca' otherwise.",
                   note = "'pcoa' only, for a dist object; 'pca' or 'pca_scaled' for an ordination; 'ca' needs non-negative values, and only one of the two can be 'ca'."),
    y_method = arg('choice', choices = c('pca', 'pca_scaled', 'ca', 'pcoa'),
                   null = "'pcoa' when `y` is a dist object, 'pca' otherwise.",
                   note = "As `x_method`, for `y`.")),

  # Associations and networks.
  assoc_network      = list(x = DIST, threshold = arg('number', min = 0, forms = c('number', 'choice'), choices = 'rmt',
                                                  note = 'Above 1, no pair passes. "rmt": the cutoff assoc_rmt() chooses, an error when it finds none.')),
  assoc_network_random = list(
                            model     = arg('choice', choices = c('rewire', 'gnm')),
                            n_random  = arg('integer', min = 1, max = 1e7),
                            n_swaps   = arg('integer', min = 1, max = 1e6, when = list(when_is('model', 'rewire'))),
                            connected = arg('logical', when = list(when_is('model', 'rewire')))),
  assoc_rmt          = list(x = DIST,
                            thresholds = arg('number', min = 0, max = 1, max_n = NA),
                            unfold     = arg('choice', choices = c('spline', 'gaussian'))),
  assoc_pairs        = list(x = DIST, threshold = arg('number', min = 0, note = 'Above 1, no pair passes.')),
  assoc_cohesion     = list(x = DIST,
                            null_model = arg('choice', choices = c('taxa_shuffle', 'row_shuffle'))),
  assoc_network_diff = list(x = DIST, y = DIST),
  assoc_network_compare = list(x = RESULT, y = RESULT, groups = SAMPLES('categorical'),
                            counts = list(note = paste(
                              'It is given to the association method that made `x` and `y`, so it may hold what that',
                              'method takes (`list_feature_assocs()`\'s `input`); `count_values` is observed with',
                              'SparCC networks, which warn about counts that are not whole numbers.'))),
  filter_features    = list(detection = FR_DETECTION, prevalence = FR_PREVALENCE, total = FR_TOTAL),
  core_features      = list(detection = FR_DETECTION, prevalence = FR_PREVALENCE,
                            detections = arg('number', min = 0, max_n = NA, note = 'Each as `detection`; all fractions or all 1 or more (with 0), of `detection`\'s kind.'),
                            prevalences = arg('number', min = 0, max_n = NA, note = 'Each as `prevalence`: fractions, numbers of samples, or both.')),
  core_abundance     = list(detection = FR_DETECTION, prevalence = FR_PREVALENCE),
  shared_features    = list(detection = FR_DETECTION, prevalence = FR_PREVALENCE),
  cross_assoc        = list(x = arg('counts', r_only = TRUE), y = SECOND_TABLE,
                            given = arg('columns', class = 'any', max_n = NA, forms = c('columns', 'formula', 'table'))),
  halla              = list(x = arg('counts', r_only = TRUE), y = SECOND_TABLE,
                            method = arg('choice', choices = c('spearman', 'pearson'))),
  coda_lasso         = list(y = SAMPLES('any'),
                            given = arg('columns', class = 'any', max_n = NA, forms = c('columns', 'formula', 'table'))),
  coda_lasso_pairwise = list(y = SAMPLES('any'),
                            given = arg('columns', class = 'any', max_n = NA, forms = c('columns', 'formula', 'table'))),
  elastic_net        = list(y = SAMPLES('any'),
                            given = arg('columns', class = 'any', max_n = NA, forms = c('columns', 'formula', 'table'))),
  random_forest      = list(y = SAMPLES('any'), criterion = arg('choice', choices = c('gini', 'entropy', 'squared_error'))),
  enterotype         = list(x = arg('object', r_only = TRUE, forms = c('counts', 'dist'))),

  # Diversity, sampling and community structure.
  hill_extrapolation = list(q = arg('choice', choices = c(0, 1, 2), max_n = 3)),
  hill_standardize   = list(q = arg('choice', choices = c(0, 1, 2), max_n = 3)),
  rarefy             = list(depth = arg('integer', min = 1, max_n = NA)),
  beta_partition     = list(index = arg('choice', choices = c('sorensen', 'jaccard', 'bray', 'ruzicka'))),
  beta_partition_multi = list(index = arg('choice', choices = c('sorensen', 'jaccard', 'bray', 'ruzicka'))),
  niche_breadth      = list(index = arg('choice', choices = c('levins_std', 'levins', 'shannon', 'hurlbert', 'feinsinger', 'occurrence'))),
  icamp              = list(
    index          = arg('choice', choices = c('confidence', 'ses_rc')),
    n_draws        = INT2,
    nti_threshold  = list(when = list(when_is('index', 'ses_rc'))),
    rc_threshold   = list(when = list(when_is('index', 'ses_rc'))),
    conf_threshold = list(when = list(when_is('index', 'confidence')))),
  niche_breadth_community = list(index = arg('choice', choices = c('levins_std', 'levins', 'shannon', 'hurlbert', 'feinsinger', 'occurrence'))),
  niche_breadth_test = list(index = arg('choice', choices = c('levins_std', 'levins', 'shannon', 'hurlbert', 'feinsinger', 'occurrence')),
                            null_model = arg('choice', choices = c('quasiswap_count', 'r2dtable'))),
  nodf_test          = list(null_model = arg('choice', choices = c('curveball', 'quasiswap', 'independent_swap', 'trial_swap', 'r00', 'r0', 'r1', 'r2', 'c0'))),
  mpd_ses            = list(null_model = arg('choice', choices = c('taxa_labels', 'richness', 'frequency', 'sample_pool', 'phylogeny_pool', 'independent_swap', 'trial_swap', 'exact'))),
  mntd_ses           = list(null_model = arg('choice', choices = c('taxa_labels', 'richness', 'frequency', 'sample_pool', 'phylogeny_pool', 'independent_swap', 'trial_swap', 'exact'))),
  species_accumulation = list(method = arg('choice', choices = c('exact', 'random', 'collector', 'coleman', 'rarefaction'))),
  abundance_classes  = list(abundant = PROB_OPEN, rare = PROB_OPEN, rule = arg('choice', choices = c('all_samples', 'mean'))),
  core_occupancy     = list(
    groups   = SAMPLES('categorical', null = 'Rank by occupancy.',
                       note = 'Time points, sites or genotypes: features are ranked by their occupancy within and across them.'),
    max_rank = arg('integer', min = 1, note = 'More than the number of features (or Inf, in R) adds them all.'),
    rule     = arg('choice', choices = c('last_increase', 'elbow')),
    increase = arg('number', min = 1, note = 'A ratio: 1.02 is an increase of 2%.')),
  conqur_tune        = list(
    prevalence = arg('number', min = 0, max = 1, max_n = NA),
    ref_batch = arg('levels', of = 'batch', max_n = NA),
    logistic_lasso = LGL_N, simple_match = LGL_N, interpolate = LGL_N, libsize = LGL_N,
    quantile_type = arg('choice', choices = c('standard', 'lasso', 'composite'), max_n = NA),
    lambda_quantile = arg('choice', choices = c('2p/n', '2p/logn'), max_n = NA)),
  replace_zeros_mult = list(delta = arg('number', min = 0, max = 1, exclusive_min = TRUE, exclusive_max = TRUE, max_n = NA)),
  replace_zeros_czm  = list(threshold = arg('number', min = 0, max = 1, exclusive_min = TRUE)),
  dbmem              = list(threshold = POS),
  geo_dist           = list(
    space  = arg('object', r_only = TRUE, forms = c('matrix', 'columns'),
                 note = 'Longitude, then latitude, in decimal degrees: a table of two columns, or two column names of `data`.'),
    method = arg('choice', choices = c('haversine', 'geodesic')),
    radius = arg('number', min = 0, max = 1e5, exclusive_min = TRUE,
                 when = list(when_is('method', 'haversine')),
                 note = 'The sphere\'s radius, in kilometres whatever `units` is.')),
  decontam           = list(method = CHOICE, threshold = arg('number', min = 0, max = 1, max_n = 2)),
  decontam_not       = list(threshold = PROB),
  sourcetracker      = list(features = LGL),
  feast              = list(seed = list(when = list(when_set('depth')))),
  first_differences  = list(x = SAMPLES('numeric', forms = c('string', 'values', 'counts'))),
  volatility         = list(x = SAMPLES('numeric', forms = c('string', 'values'))),
  percentile_norm    = list(control = CONTROL_OF_GROUPS,
                            min_prevalence = arg('number', min = 0, max = 1, note = 'A share of the batch\'s controls, or of its cases, inclusive (>=); 0 keeps every feature.')),
  dysbiosis_score    = list(control = CONTROL_OF_GROUPS,
                            quantile = arg('number', min = 0, max = 1, note = 'A sample is dysbiotic when its score is strictly above this quantile of the controls\' scores.')),
  composition_power  = list(theta = PROB, sizes = arg('integer', min = 1, max_n = NA, forms = c('integer', 'matrix'))),

  # Plots that are functions.
  plot_abundance     = list(metric = arg('choice', from = 'metrics:beta'), col = GRADIENT,
                            legend = arg('choice', choices = c('right', 'bottom'), forms = c('choice', 'logical')),
                            n_features = arg('integer', min = 1, forms = c('integer', 'logical', 'features'))),
  plot_composition   = list(legend = arg('choice', choices = c('right', 'bottom'), forms = c('choice', 'logical')),
                            clust = arg('choice', choices = c('pcoa', LINKAGE, 'none')), col = COLS_BY_NAME),
  coda_dendrogram    = list(col = COLS_BY_NAME, limits = arg('number', max_n = 2), groups = SAMPLES('categorical')),
  plot_tree          = list(tree = arg('object', r_only = TRUE, forms = c('tree', 'ordination', 'result')),
                            col = GRADIENT,
                            legend = LGL, axes = INT1),
  plot_ternary       = list(col = COLS_BY_NAME, conf_level = list(null = 'One standard deviation or error, for "sd" and "se".')),
  plot_frequency     = list(features = FEATURES),

  # The drawing functions of the kinds of result, whose arguments the
  # plot_*() functions take after `x` (`kinds` in their entries). A
  # `when` on `type` names the plots an argument is for.
  plot_mieco_dist    = list(col = GRADIENT),
  plot_mieco_cross_assoc = list(col = GRADIENT),
  plot_mieco_halla   = list(col = GRADIENT),
  plot_mieco_ancombc_pairwise = list(col = GRADIENT),
  plot_mieco_ancombc_dunnett = list(col = GRADIENT),
  plot_mieco_indicator_species = list(col = GRADIENT),
  plot_mieco_icamp = list(group = arg('string', note = 'A value of the `group` column of the `bins` part: "all", or a group.'), n_bins = INT1, col = GRADIENT),
  plot_mieco_core_features = list(col = GRADIENT),
  plot_mieco_core_occupancy = list(
    neutral = arg('result', r_only = TRUE, made_by = 'neutral_model', null = 'No neutral model.',
                  note = 'Made by neutral_model() without `groups`, from the same samples.')),
  plot_mieco_ord     = list(groups = SAMPLES('any'),
                            legend = arg('choice', choices = c('right', 'bottom'), forms = c('choice', 'logical')),
                            centroids = LGL, target = LGL,
                            arrows = arg('result', r_only = TRUE, made_by = 'ord_biplot',
                                         null = 'The ordination\'s own loadings, if it has any.',
                                         note = 'Made by ord_biplot() from this ordination and a count table (such as count_rollup(counts, rank)), as a step before the plot.'),
                            scaling = arg('choice', choices = c('form', 'covariance', 'contribution', 'sites', 'species', 'symmetric'), forms = c('choice', 'integer'))),
  # Both draw an ordination, with its arguments.
  plot_mieco_coinertia       = list(groups = SAMPLES('any'), target = LGL,
                                    legend = arg('choice', choices = c('right', 'bottom'), forms = c('choice', 'logical'))),
  plot_mieco_procrustes_test = list(groups = SAMPLES('any'), target = LGL,
                                    legend = arg('choice', choices = c('right', 'bottom'), forms = c('choice', 'logical'))),
  plot_mieco_diablo  = list(cutoff = PROB),
  plot_mieco_lefse   = list(layout = CHOICE),
  plot_mieco_shared_features      = VENN_ARGS,
  plot_mieco_varpart              = VENN_ARGS,
  plot_mieco_varpart_hierarchical = VENN_ARGS,
  plot_mieco_hill_extrapolation = list(by = arg('choice', choices = c('depth', 'size', 'completeness', 'coverage')),
                            q = NUM0),
  plot_mieco_rarefaction_curve = list(col = COLS_BY_NAME, by = arg('choice', choices = c('depth', 'coverage', 'completeness')),
                            depth = arg('number', min = 0, when = list(when_is('by', 'depth', 'completeness'))),
                            groups = SAMPLES('any'), metric = arg('string', forms = c('string', 'integer'))),
  plot_mieco_log_ratio = list(groups = SAMPLES('any'), col = COLS_BY_NAME),
  plot_mieco_cohesion = list(labels = LGL, groups = arg('object', r_only = TRUE, forms = 'values')),
  plot_mieco_network = list(labels = LGL),
  plot_mieco_network_compare = list(labels = LGL),
  plot_mieco_network_diff = list(labels = LGL),
  plot_mieco_niche_breadth = list(index = STR),
  plot_mieco_beta_partition = list(groups = SAMPLES('categorical')),
  plot_mieco_mpd_ses = list(groups = SAMPLES('categorical')),
  plot_mieco_mntd_ses = list(groups = SAMPLES('categorical')),
  plot_mieco_random_forest = list(importance = arg('choice', choices = c('impurity', 'permutation')), col = GRADIENT),
  plot_mieco_simper  = list(pairs = arg('string', max_n = NA)),
  plot_mieco_ord_surface = list(
    variable = arg('string', forms = c('string', 'integer')),
    labels   = LGL,
    levels   = arg('number', max_n = NA),
    col      = COL ),
  # predict() of each kind of model (schema_predict_entry()).
  predict_mieco_random_forest       = list(type = CHOICE),
  predict_mieco_coda_lasso          = list(type = CHOICE, data = NEW_DATA, given = NEW_GIVEN),
  predict_mieco_coda_lasso_pairwise = list(type = CHOICE, data = NEW_DATA, given = NEW_GIVEN),
  predict_mieco_elastic_net         = list(type = CHOICE, data = NEW_DATA, given = NEW_GIVEN),
  predict_mieco_splsda              = list(n_axes = arg('integer', min = 1, null = 'All of the fit\'s.'), type = arg('choice', choices = c('class', 'scores', 'dummy'))),
  predict_mieco_diablo              = list(n_axes = arg('integer', min = 1, null = 'All of the fit\'s.'), type = arg('choice', choices = c('class', 'blocks', 'scores', 'dummy'))),
  # The arguments of every plot of a split result (plot_split()).
  plot_split            = list(
    panels      = arg('string', max_n = NA, forms = c('string', 'integer'), note = 'Levels of the split, by name or number.'),
    max_panels  = INT1,
    shared_axes = arg('choice', choices = c('both', 'x', 'y', 'none')) ),
  plot_mieco_alpha_test = list(metric = arg('string', forms = c('string', 'integer')), letters = LGL),
  plot_mieco_alpha_gam  = list(metric = arg('string', forms = c('string', 'integer')), letters = LGL),
  plot_mieco_alpha_clme = list(metric = arg('string', forms = c('string', 'integer'))),
  plot_mieco_mantel_correlogram = list(alpha = PROB),
  plot_mieco_mantel_regression  = list(alpha = PROB),
  plot_mieco_distance_decay     = list(points = LGL),
  plot_mieco_phylo_signal       = list(alpha = PROB),
  plot_mieco_stochasticity_ratio = list(p_max = PROB),
  titan = list(
    gradient     = SAMPLES('numeric'),
    permutations = arg('integer', min = 2, forms = c('integer', 'matrix')),
    n_bootstraps = INT0 )
)



#------------------------------------------------------------------------------
# The help page that describes each kind's plots and the arguments of its
# drawing function (in a section "Arguments"), where it isn't
# `<kind>_plots`.
#------------------------------------------------------------------------------
PLOT_PAGES <- list(
  ancombc_dunnett       = 'ancombc_plots',
  ancombc_global        = 'ancombc_plots',
  ancombc_pairwise      = 'ancombc_plots',
  ancombc_trend         = 'ancombc_plots',
  assembly              = 'assembly_processes',
  beta_partition_multi  = 'beta_partition_plots',
  coda_lasso_pairwise   = 'coda_lasso_plots',
  da_lm                 = 'da_ttest_plots',
  da_table              = 'da_ttest_plots',
  da_wilcoxon           = 'da_ttest_plots',
  decontam_not          = 'decontam_plots',
  diablo_tune           = 'diablo_plots',
  dysbiosis_score       = 'dysbiosis_score',
  edger_exact           = 'edger_lrt_plots',
  elastic_net           = 'coda_lasso_plots',
  first_differences     = 'longitudinal_plots',
  first_distances       = 'longitudinal_plots',
  limma                 = 'limma_voom_plots',
  metagenomeseq_zig     = 'metagenomeseq_plots',
  mirkat                = 'test_plots',
  mntd_ses              = 'mpd_ses',
  mpd_ses               = 'mpd_ses',
  mrpp                  = 'test_plots',
  network_compare       = 'network_plots',
  network_diff          = 'network_plots',
  network_vulnerability = 'network_robustness_plots',
  niche_breadth_test    = 'niche_breadth_plots',
  nodf_test             = 'nodf_plots',
  permdisp              = 'test_plots',
  procrustes_test       = 'test_plots',
  species_pool_accumulation = 'species_accumulation_plots',
  splsda_tune           = 'splsda_tune',
  volatility            = 'longitudinal_plots' )



#------------------------------------------------------------------------------
# Rules between arguments, per function, from the checks the functions
# make. A rule is a list of:
#
#   when      Conditions (as an argument's `when`), all of which must hold
#             for the rule to apply; none: it always applies.
#   one_of    Exactly one of these is set.
#   any_of    At least one of these is set.
#   requires  Each of these is set.
#   forbids   None of these is given.
#
# The elements of the last four are argument names or conditions. A name is
# set when it is given, or its default is, other than NULL; for `forbids`,
# when it is given other than NULL (its default doesn't count). A
# condition is met by the value given, else the default. tests/full/
# test-mieco_schema.r breaks each rule in the function's probe call, and
# expects the function to refuse the call.
#------------------------------------------------------------------------------
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
at_most_one <- function (a, b) list(when = list(when_set(a)), forbids = b)
# nocov end

# The functions that take a tree or the features' distances.
TREE_OR_TAXA_DM <- c(
  'assembly_processes', 'beta_mntd', 'beta_mpd',
  'beta_nti', 'dpcoa', 'icamp', 'mntd', 'mntd_ses', 'mpd', 'mpd_ses',
  'weighted_beta_mntd', 'weighted_beta_mpd', 'weighted_mntd', 'weighted_mpd' )

# The differential abundance and alpha diversity models: `groups` alone is
# the model `~ groups`; a `formula` names its term of interest in `term`.
DA_MODELS <- c(
  'alpha_clme', 'alpha_gam', 'alpha_lm', 'ancombc', 'ancombc2', 'da_lm', 'deseq2', 'deseq2_lrt',
  'dirmult_lm', 'edger', 'edger_lrt', 'fastancom', 'limma', 'limma_voom',
  'linda', 'maaslin2', 'maaslin3', 'metagenomeseq_zig', 'corncob', 'rademu' )
MODEL_RULES <- list(
  list(any_of = c('groups', 'formula')),
  at_most_one('formula', 'groups'),
  list(when = list(when_set('term')), requires = 'formula') )

# The DA methods that take a pseudocount and `zeros`, alternative
# treatments of the zeros (da_zeros()).
DA_PSEUDOCOUNT_ZEROS <- c(
  'ancom', 'ancombc', 'ancombc2', 'da_wilcoxon', 'da_ttest', 'da_lm',
  'fastancom', 'limma', 'linda' )

# The wrappers: `formula` replaces `given`. A model method's `given` adjusts
# the test of `groups`, so needs them.
WRAPPER_RULES <- list(at_most_one('given', 'formula'))
GIVEN_NEEDS_GROUPS <- list(when = list(when_set('given')), requires = 'groups')

FN_RULES <- c(
  stats::setNames(rep(list(list(at_most_one('tree', 'taxa_dm'))), length(TREE_OR_TAXA_DM)), TREE_OR_TAXA_DM),
  stats::setNames(rep(list(MODEL_RULES), length(DA_MODELS)), DA_MODELS),
  list(
    alpha_ttest        = list(list(when = list(when_set('contrast')), forbids = list(when_is('pairwise', TRUE))),
                              list(when = list(when_set('subjects')), forbids = list(when_is('var_equal', TRUE)))),
    # It counts the sample itself, which the perplexity doesn't.
    largevis           = list(list(requires = list(when_above('n_neighbors', 'perplexity')))),
    alpha_wilcoxon     = list(list(when = list(when_set('contrast')), forbids = list(when_is('pairwise', TRUE))),
                              at_most_one('subjects', 'strata')),
    da_ttest           = list(list(when = list(when_set('subjects')), forbids = list(when_is('var_equal', TRUE)))),
    da_wilcoxon        = list(at_most_one('subjects', 'strata')),
    alpha_power        = list(list(any_of = c('x', 'effect_size'))),
    alpha_div          = list(list(when = list(when_set('tree'), when_is('metric', 'mpd', 'mntd', 'weighted_mpd', 'weighted_mntd')),
                                   forbids = 'taxa_dm')),
    beta_div           = list(list(when = list(when_set('tree'), when_is('metric', 'beta_mpd', 'beta_mntd', 'weighted_beta_mpd', 'weighted_beta_mntd')),
                                   forbids = 'taxa_dm')),
    assoc_network_compare = list(
      list(when = list(when_set('counts')), requires = 'groups'),
      list(when = list(when_set('groups')), requires = 'counts') ),
    coda_dendrogram    = list(at_most_one('basis', 'tree')),
    coda_lasso         = list(list(when = list(when_max('n_folds', 1)), requires = 'lambda')),
    coda_lasso_pairwise = list(list(when = list(when_max('n_folds', 1)), requires = 'lambda')),
    composition_power  = list(
      list(any_of = c('counts', 'pi')),
      list(when = list(when_set('counts')), forbids = c('pi', 'theta')),
      list(when = list(when_set('pi')), requires = c('theta', 'depths', 'sizes')) ),
    elastic_net        = list(list(when = list(when_max('n_folds', 1)), requires = 'lambda')),
    envfit             = list(
      list(any_of = c('data', 'counts')),
      list(when = list(when_not('norm', 'none')), requires = 'counts'),
      list(when = list(when_not('margin', 1L)), requires = 'counts'),
      list(when = list(when_set('pseudocount'), when_not('pseudocount', 'auto')), requires = 'counts'),
      list(when = list(when_set('formula')), requires = 'data') ),
    # (`split` needs `data` too.)
    hill_extrapolation = list(
      list(when = list(when_is('incidence', FALSE)), forbids = 'groups'),
      list(when = list(when_is('incidence', FALSE), when_null('split')), forbids = 'data') ),
    hill_standardize   = list(
      list(when = list(when_is('incidence', FALSE)), forbids = c('groups', 'data')),
      at_most_one('coverage', 'depth') ),
    isomap             = list(at_most_one('radius', 'n_neighbors')),
    mantel_correlogram = list(at_most_one('breaks', 'n_classes')),
    phylo_signal       = list(at_most_one('breaks', 'n_classes'), at_most_one('tree', 'taxa_dm')),
    distance_decay     = list(
      list(when = list(when_is('model', 'linear')), forbids = list(when_is('fit', 'glm'))),
      list(when = list(when_not('model', 'linear')), forbids = list(when_is('log_space', TRUE), when_is('similarity', FALSE))) ),
    permanova          = list(list(one_of = c('groups', 'formula')), at_most_one('strata', 'plots')),
    plot_composition   = list(
      list(when = list(when_set('split')), forbids = list(when_is('heatmap', TRUE)),
           why = 'the heatmap is of one plot, not of panels') ),
    plot_abundance     = list(
      list(when = list(when_is('group_means', TRUE), when_null('split')), requires = 'groups', forbids = 'dm'),
      list(when = list(when_is('group_means', TRUE), when_set('split')), forbids = 'dm'),
      list(when = list(when_is('norm', 'clr')), forbids = list('col_scale', when_is('other', TRUE))) ),
    plot_ternary       = list(
      list(when = list(when_is('center', TRUE)), requires = 'parts'),
      list(when = list(when_not('ellipses', 'none')), requires = 'parts'),
      list(when = list(when_is('hulls', TRUE)), requires = 'parts'),
      list(when = list(when_not('spiders', FALSE)), requires = 'parts'),
      # Features mode: the three vertices are `groups`' levels.
      list(when = list(when_null('parts')), requires = list(when_levels('groups', 3))) ),
    plot_tree          = list(list(when = list(when_set('data')), requires = 'groups')),
    mantel_regression  = list(list(any_of = c('...', 'formula'))),
    varpart            = list(list(any_of = c('...', 'sets'))),
    varpart_hierarchical = list(list(any_of = c('...', 'sets'))),
    mirkat             = list(list(when = list(when_null('split')), requires = list(when_max_levels('groups', 2)))),
    principal_response_curves = list(at_most_one('strata', 'plots')),
    # ("auto", the default depth, gives way to `coverage`.)
    rarefy             = list(list(when = list(when_set('depth'), when_not('depth', 'auto')), forbids = 'coverage')),
    alpha_test         = c(WRAPPER_RULES, list(GIVEN_NEEDS_GROUPS)),
    da_test            = c(WRAPPER_RULES, list(GIVEN_NEEDS_GROUPS)),
    dist_test          = c(WRAPPER_RULES, list(
      list(when = list(when_is('test', 'mirkat'), when_null('split')), requires = list(when_max_levels('groups', 2))),
      list(when = list(when_is('test', 'mantel_partial')), requires = 'given') )),
    # Every batch correction but percentile_norm() needs the batches.
    batch_correct      = list(list(when = list(when_not('method', 'percentile_norm')), requires = 'batch')),
    dist_ord           = WRAPPER_RULES,
    count_ord          = WRAPPER_RULES ) )

# Rules between the arguments of a kind's drawing function (its plots'
# arguments), by kind: an entry's `kinds[[k]]$rules`, which mieco_check()
# applies when it knows the kind.
KIND_RULES <- list(
  rarefaction_curve = list(list(when = list(when_is('by', 'coverage')), forbids = 'depth')) )

# When the panels of a split result are one figure instead, with the levels as
# its bars, boxes or curves: conditions on the arguments of the call that made
# the result, by kind (the core makes the figure).
SPLIT_ONE_FIGURE <- list(
  assembly            = list(when_null('groups')),
  core_features       = list(when_null('groups')),
  icamp               = list(when_null('groups')),
  stochasticity_ratio = list(when_null('groups')) )

# Rules of single models, after those they share. alpha_lm(), da_lm(): `mu` and
# `alternative` are for its t-tests, of the coefficients and of the model's
# means.
T_TESTS <- list(when_is('by', 'onedf'), when_is('pairwise', TRUE), 'at', 'trend')
for (fn in c('alpha_lm', 'da_lm'))
  FN_RULES[[fn]] <- c(FN_RULES[[fn]], list(
    list(when = list(when_not('alternative', 'two.sided')), any_of = T_TESTS),
    list(when = list(when_not('mu', 0)), any_of = T_TESTS) ))
# `statistic`: likelihood ratios test whole terms (no coefficients, means
# or pairs); the random effects' tests are likelihood ratios, never Wald
# tests. (Refusals that depend on the formula's random part, such as
# 'wald' with by = 'terms' for a mixed model, can't be rules: a condition
# reads arguments, not the formula. The functions make them.)
FN_RULES$alpha_lm <- c(FN_RULES$alpha_lm, list(
  list(when = list(when_is('statistic', 'lrt')), forbids = c(list(when_is('by', 'onedf'), when_is('pairwise', TRUE)), 'at', 'trend')),
  list(when = list(when_is('statistic', 'wald')), forbids = list(when_is('by', 'random'))) ))
FN_RULES$da_lm <- c(FN_RULES$da_lm, list(
  list(when = list(when_is('statistic', 'lrt')), forbids = c(list(when_is('by', 'onedf'), when_is('pairwise', TRUE)), 'at', 'trend')),
  list(when = list(when_is('statistic', 'wald')), forbids = list(when_is('by', 'random'))) ))
# alpha_gam(): the beta and negative binomial families estimate their
# parameter by REML or ML.
FN_RULES$alpha_gam <- c(FN_RULES$alpha_gam, list(
  list(when = list(when_is('family', 'beta', 'nb')), forbids = list(when_is('method', 'GCV.Cp'))) ))
# alpha_clme(): only these patterns have a node.
CLME_NODAL <- c('umbrella', 'valley', 'tree', 'tree_decreasing')
FN_RULES$alpha_clme <- c(FN_RULES$alpha_clme, list(
  list(when = list(do.call(when_none, as.list(c('patterns', CLME_NODAL)))), forbids = 'nodes') ))
# `split_adjust = 'all'` where the decisions are more than an adjustment of
# p-values. (The default is then 'level': FN_PARAMS_CHECKED.)
for (fn in c('mantel_correlogram', 'phylo_signal'))
  FN_RULES[[fn]] <- c(FN_RULES[[fn]], list(
    list(when = list(when_set('split'), when_is('progressive', TRUE)), forbids = list(when_is('split_adjust', 'all')),
         why = 'each class is then adjusted with the nearer classes of its level') ))
FN_RULES$ancom <- c(FN_RULES$ancom, list(
  list(when = list(when_set('split')), forbids = list(when_is('split_adjust', 'all')), why = 'ANCOM decides within each level') ))
# backward_select(): `statistic` chooses the tests of criterion = 'p_value'.
FN_RULES$backward_select <- list(
  list(when = list(when_is('criterion', 'aic', 'bic')), forbids = 'statistic') )
FN_RULES$deseq2 <- c(FN_RULES$deseq2, list(
  list(when = list(when_is('alternative', 'equivalence')), requires = list(when_min('lfc_threshold', 0, exclusive = TRUE))) ))
# `zeros` replaces the pseudocount. (It also turns off ANCOM-BC's
# pseudocount sensitivity analysis, refusing a `sensitivity` given other
# than FALSE: a rule can't say that, as a condition is met by the default,
# which ancombc2() drops with `zeros`.)
for (fn in DA_PSEUDOCOUNT_ZEROS)
  FN_RULES[[fn]] <- c(FN_RULES[[fn]], list(at_most_one('zeros', 'pseudocount')))
# ancombc2()'s `zeros` closes `counts` to proportions, on another scale
# than `bias_counts`.
FN_RULES$ancombc2 <- c(FN_RULES$ancombc2, list(at_most_one('zeros', 'bias_counts')))
# corncob()'s tests of variability need a term to test. (A formula is judged
# as mieco_check() returns it, deparsed: "~1".)
FN_RULES$corncob <- c(FN_RULES$corncob, list(
  list(when = list(when_is('variability', TRUE)), forbids = list(when_is('phi_formula', '~1')),
       why = 'the model of variability then has no term to test') ))
FN_RULES$dirmult_lm <- c(FN_RULES$dirmult_lm, list(
  list(when = list(when_set('load_sd')), requires = 'load'),
  list(when = list(when_set('load')), requires = 'load_sd') ))
FN_RULES$maaslin3 <- c(FN_RULES$maaslin3, list(
  list(when = list(when_is('warn_prevalence', TRUE)),
       requires = list(when_is('transform', 'log')), forbids = list(when_is('norm', 'rclr'))) ))

# Norms that a function refuses with some other setting (the norms it never
# takes are left out of its choices: FN_NORMS). A log-ratio norm's values
# are logs already, with negative values, which a log transform can't take;
# MaAsLin 2's logit and arcsine square root transforms are of proportions.
FN_RULES$maaslin2 <- c(FN_RULES$maaslin2, list(
  list(when = list(when_is('transform', 'logit', 'ast')), requires = list(when_is('norm', 'percent', 'none'))),
  list(when = list(when_is('transform', 'log')), forbids = list(when_is('norm', 'clr'))) ))
FN_RULES$maaslin3 <- c(FN_RULES$maaslin3, list(
  list(when = list(when_is('transform', 'log')), forbids = list(when_is('norm', 'rclr'))) ))
# CCA analyzes the counts themselves.
FN_RULES$varpart <- c(FN_RULES$varpart, list(
  list(when = list(when_is('chisquare', TRUE)), requires = list(when_is('norm', 'none'))) ))
# varpart_hierarchical(): the same, and no test with CCA.
FN_RULES$varpart_hierarchical <- c(FN_RULES$varpart_hierarchical, list(
  list(when = list(when_is('chisquare', TRUE)), requires = list(when_is('norm', 'none'), when_is('test_permutations', 0L))) ))
# A fixed-df spline has no penalty for `select` to add to; cubic
# regression and P-splines are one-dimensional, so only in a tensor product.
FN_RULES$ord_surface <- list(
  list(when = list(when_is('fx', TRUE)), requires = list(when_is('select', FALSE))),
  list(when = list(when_is('bs', 'cr', 'cs', 'ps')), requires = list(when_is('isotropic', FALSE))) )
# Indicator values are never negative; correlation indices can be.
FN_RULES$indicator_species <- list(
  list(when = list(when_is('negative', TRUE)), requires = list(when_is('index', 'r', 'r_g'))) )
# Only the t-test and the ANOVA have a closed form.
FN_RULES$alpha_power <- c(FN_RULES$alpha_power, list(
  list(when = list(when_is('analytic', TRUE)), forbids = list(when_is('test', 'alpha_wilcoxon', 'alpha_kruskal'))) ))
# ancombc()'s sensitivity analysis refits with pseudocounts, which `zeros`
# replaces. (ancombc2()'s is on by default, and dropped with `zeros`.)
FN_RULES$ancombc <- c(FN_RULES$ancombc, list(
  list(when = list(when_set('zeros')), forbids = list(when_is('sensitivity', TRUE))) ))
# The incidence indices read presence and absence: no norm.
for (fn in c('beta_partition', 'beta_partition_multi'))
  FN_RULES[[fn]] <- c(FN_RULES[[fn]], list(
    list(when = list(when_is('index', 'sorensen', 'jaccard')), requires = list(when_is('norm', 'none'))) ))



#------------------------------------------------------------------------------
# What values each function's count table may hold (mieco_schema()'s
# `count_values`), for the functions that take one and are neither a method
# of a registry (METHOD_INFO's `input`) nor a wrapper (the method decides).
# Observed by data-raw/fn_count_values.r, and again by
# tests/full/{build,validation}/test-mieco_schema.r: don't edit by hand.
#------------------------------------------------------------------------------
FN_COUNT_VALUES <- list(
  counts = c(
    'alpha_div_rarefied', 'assembly_processes', 'assoc_network_compare',
    'beta_div_rarefied', 'conqur_tune', 'dmm', 'hill_extrapolation', 'icamp',
    'hill_standardize', 'neutral_model', 'niche_breadth_test',
    'qmp_rarefy', 'rarefaction_curve', 'rarefy', 'raup_crick_bray',
    'sourcetracker', 'feast', 'stochasticity_ratio' ),
  proportions = c(
    'abundance_classes', 'alr', 'assoc_cohesion', 'assoc_network_robustness',
    'balance', 'beta_nti', 'beta_partition', 'beta_partition_multi',
    'coda_dendrogram', 'coda_lasso', 'coda_lasso_pairwise',
    'composition_power', 'core_abundance', 'core_features', 'core_occupancy', 'cross_assoc',
    'decontam', 'decontam_not', 'elastic_net', 'enterotype', 'feature_volatility', 'halla', 'ilr',
    'log_ratio', 'mntd_ses', 'mpd_ses', 'niche_breadth',
    'niche_breadth_community', 'nmit', 'nodf', 'nodf_test', 'philr', 'phylo_signal',
    'mieco_data', 'plot_composition', 'plot_frequency', 'plot_ternary',
    'principal_response_curves', 'qmp_scale', 'random_forest',
    'raup_crick_null', 'rpca_joint', 'shared_features', 'species_accumulation',
    'species_pool', 'species_pool_accumulation', 'valencia',
    'variation_array', 'varpart', 'varpart_hierarchical', 'weighted_nodf', 'zero_pattern' ),
  abundances = c(
    'coinertia', 'count_rollup', 'ctf', 'diablo', 'diablo_tune', 'envfit', 'filter_features', 'first_differences',
    'forward_select', 'ord_biplot', 'plot_abundance', 'simper',
    'size_factors', 'splsda_tune', 'structural_zeros', 'titan', 'write_biom' ) )



#------------------------------------------------------------------------------
# What each function returns, as its call in tests/full/schema_probes.r
# returns it (the tests check that it still does): `class`, the R classes;
# for a mieco result, `kind`, its `.mieco$kind`; and `plots`, the plots it
# can have, the default first, where they aren't those of MIECO_PLOTS for
# its kind. `plots_depend`: the result's constructor chooses its plots, and
# their order, from what it holds (a result's own `.mieco$plots` says),
# among those of MIECO_PLOTS. The tables of a result, where they are not
# all those of its kind (RESULT_PARTS), are in FN_PARTS, below. The plot_<type>() functions that draw results
# are not listed: they return their input (see ?mieco_plots).
#------------------------------------------------------------------------------
FN_RETURNS <- list(
  abundance_classes = list(class = c('mieco', 'data.frame'), kind = c('abundance_classes', 'features')),
  core_occupancy = list(class = c('mieco', 'data.frame'), kind = c('core_occupancy', 'features')),
  ace = list(class = 'mieco', kind = 'alpha'),
  aitchison = list(class = c('mieco', 'dist'), kind = 'dist'),
  alpha_cor = list(class = c('mieco', 'data.frame'), kind = c('alpha_cor', 'alpha_test'), plots_depend = TRUE),
  alpha_div = list(class = 'mieco', kind = 'alpha'),
  alpha_div_rarefied = list(class = 'mieco', kind = 'alpha'),
  alpha_kruskal = list(class = c('mieco', 'data.frame'), kind = c('alpha_kruskal', 'alpha_test'), plots_depend = TRUE),
  alpha_lm = list(class = c('mieco', 'data.frame'), kind = c('alpha_lm', 'alpha_test'), plots_depend = TRUE),
  alpha_gam = list(class = c('mieco', 'data.frame'), kind = c('alpha_gam', 'alpha_test'), plots_depend = TRUE),
  alpha_clme = list(class = c('mieco', 'data.frame'), kind = c('alpha_clme', 'alpha_test')),
  alpha_power = list(class = c('mieco', 'data.frame'), kind = 'power'),
  alpha_table = list(class = 'data.frame'),
  alpha_test = list(class = c('mieco', 'data.frame'), kind = c('alpha_kruskal', 'alpha_test'), plots_depend = TRUE),
  alpha_ttest = list(class = c('mieco', 'data.frame'), kind = c('alpha_ttest', 'alpha_test'), plots_depend = TRUE),
  alpha_wilcoxon = list(class = c('mieco', 'data.frame'), kind = c('alpha_wilcoxon', 'alpha_test'), plots_depend = TRUE),
  alr = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  alt_gower = list(class = c('mieco', 'dist'), kind = 'dist'),
  ancom = list(class = c('mieco', 'data.frame'), kind = c('ancom', 'da', 'features')),
  ancombc = list(class = c('mieco', 'data.frame'), kind = c('ancombc', 'da', 'features')),
  ancombc2 = list(class = c('mieco', 'data.frame'), kind = c('ancombc', 'da', 'features')),
  ancombc_dunnett = list(class = c('mieco', 'data.frame'), kind = 'ancombc_dunnett'),
  ancombc_global = list(class = c('mieco', 'data.frame'), kind = 'ancombc_global'),
  ancombc_pairwise = list(class = c('mieco', 'data.frame'), kind = 'ancombc_pairwise'),
  ancombc_trend = list(class = c('mieco', 'data.frame'), kind = 'ancombc_trend'),
  anosim = list(class = 'mieco', kind = c('anosim', 'test')),
  assembly_processes = list(class = c('mieco', 'data.frame'), kind = 'assembly'),
  icamp = list(class = 'mieco', kind = 'icamp'),
  assoc_cohesion = list(class = c('mieco', 'data.frame'), kind = 'cohesion'),
  assoc_network = list(class = 'mieco', kind = 'network', plots_depend = TRUE),
  assoc_network_compare = list(class = 'mieco', kind = 'network_compare'),
  assoc_network_diff = list(class = c('mieco', 'data.frame'), kind = 'network_diff'),
  assoc_network_robustness = list(class = c('mieco', 'data.frame'), kind = 'network_robustness'),
  assoc_network_vulnerability = list(class = c('mieco', 'data.frame'), kind = 'network_vulnerability', plots_depend = TRUE),
  assoc_rmt = list(class = c('mieco', 'data.frame'), kind = 'assoc_rmt'),
  assoc_network_random = list(class = c('mieco', 'data.frame'), kind = 'network_random'),
  assoc_pairs = list(class = c('mieco', 'data.frame'), kind = 'assoc_pairs'),
  assoc_pearson = list(class = c('mieco', 'dist'), kind = 'dist'),
  assoc_spearman = list(class = c('mieco', 'dist'), kind = 'dist'),
  balance = list(class = 'mieco', kind = 'log_ratio'),
  batch_correct = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots_depend = TRUE),
  berger = list(class = 'mieco', kind = 'alpha'),
  beta_div = list(class = c('mieco', 'dist'), kind = 'dist'),
  beta_div_rarefied = list(class = c('mieco', 'dist'), kind = 'dist'),
  beta_mntd = list(class = c('mieco', 'dist'), kind = 'dist'),
  beta_mpd = list(class = c('mieco', 'dist'), kind = 'dist'),
  beta_nti = list(class = c('mieco', 'dist'), kind = 'dist'),
  beta_partition = list(class = 'mieco', kind = 'beta_partition'),
  beta_partition_multi = list(class = 'mieco', kind = 'beta_partition_multi'),
  bhattacharyya = list(class = c('mieco', 'dist'), kind = 'dist'),
  binomial_deviance = list(class = c('mieco', 'dist'), kind = 'dist'),
  bioenv = list(class = c('mieco', 'data.frame'), kind = 'bioenv'),
  blas_threads = list(class = 'integer'),
  bray = list(class = c('mieco', 'dist'), kind = 'dist'),
  bray_balanced = list(class = c('mieco', 'dist'), kind = 'dist'),
  bray_gradient = list(class = c('mieco', 'dist'), kind = 'dist'),
  brillouin = list(class = 'mieco', kind = 'alpha'),
  bwpd = list(class = 'mieco', kind = 'alpha'),
  ca = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  canberra = list(class = c('mieco', 'dist'), kind = 'dist'),
  cao = list(class = c('mieco', 'dist'), kind = 'dist'),
  capda = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  capscale = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  cca = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  chao1 = list(class = 'mieco', kind = 'alpha'),
  chao_jaccard = list(class = c('mieco', 'dist'), kind = 'dist'),
  chebyshev = list(class = c('mieco', 'dist'), kind = 'dist'),
  chisq_distance = list(class = c('mieco', 'dist'), kind = 'dist'),
  chord = list(class = c('mieco', 'dist'), kind = 'dist'),
  clark = list(class = c('mieco', 'dist'), kind = 'dist'),
  coda_dendrogram = list(class = 'data.frame'),
  coda_lasso = list(class = c('mieco', 'data.frame'), kind = c('coda_lasso', 'model', 'features'), plots_depend = TRUE),
  coda_lasso_pairwise = list(class = c('mieco', 'data.frame'), kind = c('coda_lasso_pairwise', 'model', 'features'), plots_depend = TRUE),
  combat = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots_depend = TRUE),
  combat_seq = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots_depend = TRUE),
  composition_power = list(class = c('mieco', 'data.frame'), kind = 'power'),
  conqur = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots = 'means'),
  conqur_tune = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots = 'means'),
  core_abundance = list(class = 'mieco', kind = c('core_abundance', 'alpha')),
  core_features = list(class = c('mieco', 'data.frame'), kind = c('core_features', 'features'), plots_depend = TRUE),
  count_ord = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots_depend = TRUE),
  count_rollup = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  filter_features = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  cross_assoc = list(class = c('mieco', 'data.frame'), kind = 'cross_assoc'),
  halla = list(class = c('mieco', 'data.frame'), kind = 'halla'),
  ctf = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = c('scatter', 'rank', 'curve')),
  da_lm = list(class = c('mieco', 'data.frame'), kind = c('da_lm', 'da', 'features'), plots_depend = TRUE),
  da_sensitivity = list(class = c('mieco', 'data.frame'), kind = 'da_sensitivity', plots_depend = TRUE),
  da_table = list(class = 'data.frame'),
  da_test = list(class = c('mieco', 'data.frame'), kind = c('da_lm', 'da', 'features'), plots_depend = TRUE),
  da_ttest = list(class = c('mieco', 'data.frame'), kind = c('da_ttest', 'da', 'features')),
  da_wilcoxon = list(class = c('mieco', 'data.frame'), kind = c('da_wilcoxon', 'da', 'features')),
  dbmem = list(class = c('mieco', 'matrix', 'array'), kind = 'dbmem'),
  dbrda = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  dca = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  decontam = list(class = c('mieco', 'data.frame'), kind = c('decontam', 'features'), plots_depend = TRUE),
  decontam_not = list(class = c('mieco', 'data.frame'), kind = c('decontam_not', 'features'), plots_depend = TRUE),
  deseq2 = list(class = c('mieco', 'data.frame'), kind = c('deseq2', 'da', 'features')),
  deseq2_lrt = list(class = c('mieco', 'data.frame'), kind = c('deseq2', 'da', 'features')),
  diablo = list(class = 'mieco', kind = c('diablo', 'model'), plots_depend = TRUE),
  diablo_tune = list(class = 'mieco', kind = 'diablo_tune'),
  diffusion_map = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  dirmult_lm = list(class = c('mieco', 'data.frame'), kind = c('dirmult_lm', 'da', 'features')),
  dirmult_ttest = list(class = c('mieco', 'data.frame'), kind = c('dirmult_ttest', 'da', 'features')),
  dist_ord = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots_depend = TRUE),
  dist_test = list(class = 'mieco', kind = c('permanova', 'test')),
  divergence = list(class = c('mieco', 'dist'), kind = 'dist'),
  dmm = list(class = c('mieco', 'data.frame'), kind = c('dmm', 'types'), plots_depend = TRUE),
  dominance = list(class = 'mieco', kind = 'alpha'),
  dysbiosis_score = list(class = 'mieco', kind = c('dysbiosis_score', 'alpha')),
  dpcoa = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  edger = list(class = c('mieco', 'data.frame'), kind = c('edger', 'da', 'features')),
  edger_exact = list(class = c('mieco', 'data.frame'), kind = c('edger_exact', 'da', 'features')),
  edger_lrt = list(class = c('mieco', 'data.frame'), kind = c('edger_lrt', 'da', 'features')),
  elastic_net = list(class = c('mieco', 'data.frame'), kind = c('elastic_net', 'model', 'features'), plots_depend = TRUE),
  enterotype = list(class = c('mieco', 'data.frame'), kind = c('enterotype', 'types'), plots_depend = TRUE),
  envfit = list(class = c('mieco', 'data.frame'), kind = 'envfit'),
  euclidean = list(class = c('mieco', 'dist'), kind = 'dist'),
  faith = list(class = 'mieco', kind = 'alpha'),
  fastancom = list(class = c('mieco', 'data.frame'), kind = c('fastancom', 'da', 'features')),
  feature_assoc = list(class = c('mieco', 'dist'), kind = 'dist'),
  feature_volatility = list(class = 'mieco', kind = 'feature_volatility'),
  first_differences = list(class = c('mieco', 'data.frame'), kind = 'first_differences'),
  first_distances = list(class = c('mieco', 'data.frame'), kind = 'first_distances'),
  fisher = list(class = 'mieco', kind = 'alpha'),
  forward_select = list(class = c('mieco', 'data.frame'), kind = 'forward_select'),
  geo_dist = list(class = c('mieco', 'dist'), kind = 'dist'),
  backward_select = list(class = c('mieco', 'data.frame'), kind = 'backward_select'),
  generalized_unifrac = list(class = c('mieco', 'dist'), kind = 'dist'),
  gini = list(class = 'mieco', kind = 'alpha'),
  goods_coverage = list(class = 'mieco', kind = 'alpha'),
  gower = list(class = c('mieco', 'dist'), kind = 'dist'),
  hamming = list(class = c('mieco', 'dist'), kind = 'dist'),
  heip = list(class = 'mieco', kind = 'alpha'),
  hellinger = list(class = c('mieco', 'dist'), kind = 'dist'),
  hill = list(class = 'mieco', kind = 'alpha'),
  hill_extrapolation = list(class = 'mieco', kind = 'hill_extrapolation'),
  hill_phylo = list(class = 'mieco', kind = 'alpha'),
  hill_standardize = list(class = c('mieco', 'matrix', 'array'), kind = 'hill_standardize'),
  horn = list(class = c('mieco', 'dist'), kind = 'dist'),
  ilr = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  indicator_species = list(class = c('mieco', 'data.frame'), kind = c('indicator_species', 'da', 'features')),
  inv_simpson = list(class = 'mieco', kind = 'alpha'),
  is_mieco = list(class = 'logical'),
  result_parts = list(class = 'character'),
  isomap = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  jaccard = list(class = c('mieco', 'dist'), kind = 'dist'),
  jaccard_nestedness = list(class = c('mieco', 'dist'), kind = 'dist'),
  jaccard_turnover = list(class = c('mieco', 'dist'), kind = 'dist'),
  jensen = list(class = c('mieco', 'dist'), kind = 'dist'),
  jsd = list(class = c('mieco', 'dist'), kind = 'dist'),
  kulczynski = list(class = c('mieco', 'dist'), kind = 'dist'),
  lda = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  lefse = list(class = c('mieco', 'data.frame'), kind = c('lefse', 'da', 'features'), plots_depend = TRUE),
  limma = list(class = c('mieco', 'data.frame'), kind = c('limma', 'da', 'features')),
  limma_voom = list(class = c('mieco', 'data.frame'), kind = c('limma_voom', 'da', 'features')),
  linda = list(class = c('mieco', 'data.frame'), kind = c('linda', 'da', 'features')),
  list_alpha_tests = list(class = 'data.frame'),
  list_batch_corrections = list(class = 'data.frame'),
  list_count_ords = list(class = 'data.frame'),
  list_da_tests = list(class = 'data.frame'),
  list_dist_ords = list(class = 'data.frame'),
  list_dist_tests = list(class = 'data.frame'),
  list_feature_assocs = list(class = 'data.frame'),
  list_methods = list(class = 'data.frame'),
  list_metrics = list(class = 'data.frame'),
  list_norms = list(class = 'data.frame'),
  list_gradients = list(class = 'data.frame'),
  list_references = list(class = 'data.frame'),
  list_wrappers = list(class = 'data.frame'),
  list_zero_replacements = list(class = 'data.frame'),
  log_ratio = list(class = 'mieco', kind = 'log_ratio'),
  methods_text = list(class = 'mieco', kind = 'methods_text'),
  read_result = list(class = 'mieco'),
  write_result = list(class = 'character'),
  save_plot = list(class = 'character'),
  log_ratio_features = list(class = 'list'),
  split_level = list(class = c('mieco', 'data.frame'), kind = c('alpha_kruskal', 'alpha_test'), plots_depend = TRUE),
  lorentzian = list(class = c('mieco', 'dist'), kind = 'dist'),
  maaslin2 = list(class = c('mieco', 'data.frame'), kind = c('maaslin2', 'da', 'features')),
  maaslin3 = list(class = c('mieco', 'data.frame'), kind = c('maaslin3', 'da', 'features')),
  mahalanobis_distance = list(class = c('mieco', 'dist'), kind = 'dist'),
  manhattan = list(class = c('mieco', 'dist'), kind = 'dist'),
  mantel = list(class = 'mieco', kind = c('mantel', 'test')),
  mantel_correlogram = list(class = c('mieco', 'data.frame'), kind = 'mantel_correlogram'),
  distance_decay = list(class = c('mieco', 'data.frame'), kind = 'distance_decay'),
  phylo_signal = list(class = c('mieco', 'data.frame'), kind = c('phylo_signal', 'mantel_correlogram')),
  stochasticity_ratio = list(class = c('mieco', 'data.frame'), kind = 'stochasticity_ratio', plots_depend = TRUE),
  mantel_partial = list(class = 'mieco', kind = c('mantel', 'test')),
  mantel_regression = list(class = 'mieco', kind = 'mantel_regression'),
  margalef = list(class = 'mieco', kind = 'alpha'),
  match_alpha_test = list(class = 'list'),
  match_batch_correction = list(class = 'list'),
  match_count_ord = list(class = 'list'),
  match_da_test = list(class = 'list'),
  match_dist_ord = list(class = 'list'),
  match_dist_test = list(class = 'list'),
  match_feature_assoc = list(class = 'list'),
  match_metric = list(class = 'list'),
  match_norm = list(class = 'list'),
  match_zero_replacement = list(class = 'list'),
  matusita = list(class = c('mieco', 'dist'), kind = 'dist'),
  mcintosh = list(class = 'mieco', kind = 'alpha'),
  mcintosh_evenness = list(class = 'mieco', kind = 'alpha'),
  mds = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  menhinick = list(class = 'mieco', kind = 'alpha'),
  metagenomeseq = list(class = c('mieco', 'data.frame'), kind = c('metagenomeseq', 'da', 'features')),
  metagenomeseq_zig = list(class = c('mieco', 'data.frame'), kind = c('metagenomeseq_zig', 'da', 'features')),
  corncob = list(class = c('mieco', 'data.frame'), kind = c('corncob', 'da', 'features')),
  rademu = list(class = c('mieco', 'data.frame'), kind = c('rademu', 'da', 'features')),
  mieco_check = list(class = 'list'),
  mieco_cli = list(class = 'integer'),
  mieco_data = list(class = 'list'),
  mieco_resolve = list(class = 'list'),
  mieco_schema = list(class = 'list'),
  minkowski = list(class = c('mieco', 'dist'), kind = 'dist'),
  mirkat = list(class = 'mieco', kind = c('mirkat', 'test'), plots_depend = TRUE),
  mmuphin = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots_depend = TRUE),
  mntd = list(class = 'mieco', kind = 'alpha'),
  mntd_ses = list(class = c('mieco', 'data.frame'), kind = 'mntd_ses'),
  moran_i = list(class = 'mieco', kind = c('moran_i', 'test')),
  morisita = list(class = c('mieco', 'dist'), kind = 'dist'),
  motyka = list(class = c('mieco', 'dist'), kind = 'dist'),
  mountford = list(class = c('mieco', 'dist'), kind = 'dist'),
  mpd = list(class = 'mieco', kind = 'alpha'),
  mpd_ses = list(class = c('mieco', 'data.frame'), kind = 'mpd_ses'),
  mrpp = list(class = 'mieco', kind = c('mrpp', 'test')),
  n_cpus = list(class = 'integer'),
  neutral_model = list(class = c('mieco', 'data.frame'), kind = c('neutral_model', 'features')),
  niche_breadth = list(class = c('mieco', 'data.frame'), kind = c('niche_breadth', 'features')),
  niche_breadth_community = list(class = 'numeric'),
  niche_breadth_test = list(class = c('mieco', 'data.frame'), kind = c('niche_breadth_test', 'features')),
  nmds = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  nmit = list(class = c('mieco', 'dist'), kind = 'dist'),
  nodf = list(class = 'mieco', kind = 'nodf'),
  nodf_test = list(class = 'mieco', kind = c('nodf_test', 'test')),
  normalize = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  normalized_unifrac = list(class = c('mieco', 'dist'), kind = 'dist'),
  observed = list(class = 'mieco', kind = 'alpha'),
  ochiai = list(class = c('mieco', 'dist'), kind = 'dist'),
  oplsda = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  largevis = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  pacmap = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  phate = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  pairwise_letters = list(class = c('mieco', 'data.frame'), kind = 'pairwise_letters'),
  pca = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  pcoa = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  ord_biplot = list(class = c('mieco', 'matrix', 'array'), kind = 'ord_biplot'),
  ord_surface = list(class = c('mieco', 'data.frame'), kind = 'ord_surface'),
  percentile_norm = list(class = c('mieco', 'matrix', 'array'), kind = 'batch', plots = 'means'),
  permanova = list(class = 'mieco', kind = c('permanova', 'test')),
  permanova_power = list(class = c('mieco', 'data.frame'), kind = 'power'),
  permdisp = list(class = 'mieco', kind = c('permdisp', 'test')),
  phi_s = list(class = c('mieco', 'dist'), kind = 'dist'),
  philr = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  philr_distance = list(class = c('mieco', 'dist'), kind = 'dist'),
  pielou = list(class = 'mieco', kind = 'alpha'),
  plot_abundance = list(class = 'list'),
  plot_composition = list(class = 'list'),
  plot_frequency = list(class = 'data.frame'),
  plot_ternary = list(class = 'data.frame'),
  plot_tree = list(class = 'data.frame'),
  plsda = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  principal_response_curves = list(class = 'mieco', kind = 'prc'),
  procrustes = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  procrustes_test = list(class = 'mieco', kind = c('procrustes_test', 'test')),
  coinertia = list(class = 'mieco', kind = 'coinertia', plots_depend = TRUE),
  prune_tree = list(class = 'phylo'),
  titan = list(class = c('mieco', 'data.frame'), kind = c('titan', 'features')),
  psym_chisq = list(class = c('mieco', 'dist'), kind = 'dist'),
  qmp_rarefy = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  qmp_scale = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  random_forest = list(class = 'mieco', kind = c('random_forest', 'model'), plots_depend = TRUE),
  rarefaction_curve = list(class = c('mieco', 'data.frame'), kind = 'rarefaction_curve'),
  rarefy = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  raup_crick = list(class = c('mieco', 'dist'), kind = 'dist'),
  raup_crick_bray = list(class = c('mieco', 'dist'), kind = 'dist'),
  raup_crick_null = list(class = c('mieco', 'dist'), kind = 'dist'),
  rda = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  read_biom = list(class = c('moxi', 'mieco')),
  read_moxi = list(class = c('moxi', 'mieco')),
  read_tree = list(class = 'phylo'),
  renyi = list(class = 'mieco', kind = 'alpha'),
  replace_zeros = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  replace_zeros_bl = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  replace_zeros_czm = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  replace_zeros_gbm = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  replace_zeros_mult = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  replace_zeros_sq = list(class = c('mieco', 'matrix', 'array'), kind = 'table'),
  rho_p = list(class = c('mieco', 'dist'), kind = 'dist'),
  robust_aitchison = list(class = c('mieco', 'dist'), kind = 'dist'),
  root_midpoint = list(class = 'phylo'),
  rpca = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  rpca_joint = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = c('scatter', 'rank', 'curve')),
  rpca_phylo = list(class = c('mieco', 'matrix', 'array'), kind = 'ord'),
  secom_dcor = list(class = c('mieco', 'dist'), kind = 'dist'),
  secom_pearson = list(class = c('mieco', 'dist'), kind = 'dist'),
  secom_spearman = list(class = c('mieco', 'dist'), kind = 'dist'),
  shannon = list(class = 'mieco', kind = 'alpha'),
  shannon_phylo = list(class = 'mieco', kind = 'alpha'),
  shared_features = list(class = c('mieco', 'data.frame'), kind = 'shared_features', plots_depend = TRUE),
  simper = list(class = c('mieco', 'data.frame'), kind = c('simper', 'features')),
  simpson = list(class = 'mieco', kind = 'alpha'),
  simpson_evenness = list(class = 'mieco', kind = 'alpha'),
  size_factors = list(class = 'numeric'),
  soergel = list(class = c('mieco', 'dist'), kind = 'dist'),
  soergel_balanced = list(class = c('mieco', 'dist'), kind = 'dist'),
  soergel_gradient = list(class = c('mieco', 'dist'), kind = 'dist'),
  sorensen = list(class = c('mieco', 'dist'), kind = 'dist'),
  sorensen_nestedness = list(class = c('mieco', 'dist'), kind = 'dist'),
  sorensen_turnover = list(class = c('mieco', 'dist'), kind = 'dist'),
  sourcetracker = list(class = c('mieco', 'matrix', 'array'), kind = 'source'),
  feast = list(class = c('mieco', 'matrix', 'array'), kind = 'source'),
  sparcc = list(class = c('mieco', 'dist'), kind = 'dist'),
  species_accumulation = list(class = c('mieco', 'data.frame'), kind = 'species_accumulation', plots_depend = TRUE),
  species_pool = list(class = c('mieco', 'data.frame'), kind = 'species_pool'),
  species_pool_accumulation = list(class = c('mieco', 'data.frame'), kind = 'species_pool_accumulation'),
  spiec_easi_glasso = list(class = c('mieco', 'dist'), kind = 'dist', plots = c('heatmap', 'curve')),
  spiec_easi_mb = list(class = c('mieco', 'dist'), kind = 'dist', plots = c('heatmap', 'curve')),
  splsda = list(class = c('mieco', 'matrix', 'array'), kind = c('splsda', 'model', 'ord')),
  splsda_tune = list(class = 'mieco', kind = 'splsda_tune'),
  squared_chisq = list(class = c('mieco', 'dist'), kind = 'dist'),
  squared_chord = list(class = c('mieco', 'dist'), kind = 'dist'),
  squared_euclidean = list(class = c('mieco', 'dist'), kind = 'dist'),
  squares = list(class = 'mieco', kind = 'alpha'),
  strong = list(class = 'mieco', kind = 'alpha'),
  structural_zeros = list(class = c('matrix', 'array')),
  subject_summary = list(class = 'data.frame'),
  topsoe = list(class = c('mieco', 'dist'), kind = 'dist'),
  tsallis = list(class = 'mieco', kind = 'alpha'),
  tsne = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  umap = list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'),
  unweighted_unifrac = list(class = c('mieco', 'dist'), kind = 'dist'),
  valencia = list(class = c('mieco', 'data.frame'), kind = c('valencia', 'types'), plots_depend = TRUE),
  variance_adjusted_unifrac = list(class = c('mieco', 'dist'), kind = 'dist'),
  variation_array = list(class = c('mieco', 'matrix', 'array'), kind = 'variation_array'),
  varpart = list(class = c('mieco', 'data.frame'), kind = 'varpart'),
  varpart_hierarchical = list(class = c('mieco', 'data.frame'), kind = 'varpart_hierarchical', plots_depend = TRUE),
  vif = list(class = 'mieco', kind = 'vif'),
  vlr = list(class = c('mieco', 'dist'), kind = 'dist'),
  volatility = list(class = 'mieco', kind = 'volatility'),
  wave_hedges = list(class = c('mieco', 'dist'), kind = 'dist'),
  weighted_beta_mntd = list(class = c('mieco', 'dist'), kind = 'dist'),
  weighted_beta_mpd = list(class = c('mieco', 'dist'), kind = 'dist'),
  weighted_mntd = list(class = 'mieco', kind = 'alpha'),
  weighted_mpd = list(class = 'mieco', kind = 'alpha'),
  weighted_nodf = list(class = 'mieco', kind = 'nodf'),
  weighted_unifrac = list(class = c('mieco', 'dist'), kind = 'dist'),
  write_biom = list(class = 'character'),
  zero_pattern = list(class = 'mieco', kind = 'zero_pattern')
)




#------------------------------------------------------------------------------
# The tables (as.data.frame()'s `part`) that a function's results can have,
# for the kinds whose functions differ: tests, ordinations and source
# tracking. RESULT_PARTS has every part of a kind. Checked by
# tests/full/build/test-probes.r against each function's probe result.
#------------------------------------------------------------------------------
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
parts_of <- function (fns, ...) stats::setNames(rep(list(c(...)), length(fns)), fns)
# nocov end
FN_PARTS <- c(
  parts_of(c('mantel', 'mantel_partial', 'moran_i', 'nodf_test', 'procrustes_test'), 'test'),
  parts_of('mirkat', 'test', 'kernels'),
  parts_of(c('anosim', 'mrpp'), 'test', 'pairwise'),
  parts_of(c('permanova', 'permdisp'), 'test', 'table', 'pairwise'),
  parts_of(c('diffusion_map', 'dpcoa', 'isomap', 'largevis', 'lda', 'pacmap', 'pcoa', 'umap'), 'scores', 'axes'),
  parts_of(c('capda', 'mds', 'nmds', 'phate', 'procrustes', 'tsne'), 'scores', 'axes', 'fit'),
  parts_of(c('ca', 'dca', 'pca', 'plsda', 'rpca', 'rpca_phylo', 'splsda'), 'scores', 'axes', 'loadings'),
  parts_of('oplsda', 'scores', 'axes', 'loadings', 'fit'),
  # `biplot`: of the constraints, when there are any, as rda()'s `fit`.
  parts_of(c('dbrda', 'capscale', 'dist_ord'), 'scores', 'axes', 'biplot', 'fit'),
  parts_of(c('rda', 'cca', 'count_ord'), 'scores', 'axes', 'loadings', 'biplot', 'fit'),
  parts_of('rpca_joint', 'scores', 'axes', 'loadings', 'cv_error'),
  parts_of('ctf', 'scores', 'axes', 'loadings', 'state_loadings', 'trajectories', 'feature_trajectories'),
  parts_of('sourcetracker', 'proportions', 'sd'),
  parts_of('feast', 'proportions', 'fit') )



#------------------------------------------------------------------------------
# Overrides found by checking the specs against the functions (the probes
# of tests/full/{build,validation}/test-mieco_schema.r). Merged into FN_PARAMS.
#------------------------------------------------------------------------------
PAIRWISE_ONLY <- list(when = list(when_is('pairwise', TRUE)))
PAIRWISE_OR_SPLIT <- list(when = list(when_any(when_is('pairwise', TRUE), when_set('split'))))
OF_GROUPS_OR_SPLIT <- list(when = list(when_any(when_set('groups'), when_set('split')), when_any(when_is('compare', TRUE), when_set('split'))))
PROGRESSIVE_SPLIT  <- list(default_expr = "if (progressive) 'level' else 'all'",
                           note = 'With `progressive = TRUE`, each level is adjusted alone: "all" is an error.')
# Of functions that go through the levels of a split `ord`.
OF_SPLIT_ORD <- list(
  p_adjust     = list(note = 'Only for an `ord` made with `split`.'),
  split_adjust = arg('choice', choices = FORMALS, note = 'Only for an `ord` made with `split`.') )
ALPHA_LEFT_OPEN <- arg('number', min = 0, max = 1, exclusive_min = TRUE)

# The alpha diversity metrics that take an order.
OF_ORDER_Q <- c('hill', 'renyi', 'tsallis', 'hill_phylo')

# The gemelli methods fit at most 10 axes.
UP_TO_10_AXES <- arg('integer', min = 1, max = 10)

FN_PARAMS_CHECKED <- list(
  alpha_div          = list(cutoff = list(when = list(when_is('metric', 'ace'))),
                            q      = list(when = list(when_is('metric', OF_ORDER_Q))),
                            theta  = list(when = list(when_is('metric', 'bwpd'))),
                            digits = list(when = list(when_is('metric', 'fisher'))),
                            bias_corrected = list(when = list(when_is('metric', 'chao1')))),
  alpha_div_rarefied = list(cutoff = list(when = list(when_is('metric', 'ace'))),
                            q      = list(when = list(when_is('metric', OF_ORDER_Q))),
                            theta  = list(when = list(when_is('metric', 'bwpd'))),
                            digits = list(when = list(when_is('metric', 'fisher'))),
                            bias_corrected = list(when = list(when_is('metric', 'chao1')))),
  species_accumulation = list(
    permutations = arg('integer', min = 1, forms = c('integer', 'matrix'), when = list(when_is('method', 'random'))),
    seed         = list(when = list(when_is('method', 'random'))),
    conditioned  = list(when = list(when_is('method', 'exact'))),
    gamma        = list(when = list(when_is('method', 'exact'), when_is('conditioned', FALSE)))),
  alpha_kruskal      = list(p_adjust = PAIRWISE_OR_SPLIT, posthoc = PAIRWISE_ONLY),
  alpha_lm           = list(p_adjust = PAIRWISE_OR_SPLIT),
  alpha_cor          = list(p_adjust = list(when = list(when_set('split')))),
  alpha_gam          = list(p_adjust = PAIRWISE_OR_SPLIT),
  alpha_ttest        = list(p_adjust = PAIRWISE_OR_SPLIT),
  alpha_wilcoxon     = list(p_adjust = PAIRWISE_OR_SPLIT),
  capda              = list(p_adjust = list(when = list(when_set('split')))),
  envfit             = OF_SPLIT_ORD,
  ord_surface        = OF_SPLIT_ORD,
  anosim             = list(p_adjust = PAIRWISE_OR_SPLIT),
  mrpp               = list(p_adjust = PAIRWISE_OR_SPLIT),
  permanova          = list(p_adjust = PAIRWISE_OR_SPLIT),
  permdisp           = list(p_adjust = PAIRWISE_OR_SPLIT),
  mirkat             = list(p_adjust = list(when = list(when_set('split')))),
  coinertia          = list(p_adjust = list(when = list(when_set('split')))),
  procrustes_test    = list(p_adjust = list(when = list(when_set('split')))),
  # Of the comparisons of the groups; and of a split, of every table.
  distance_decay      = list(p_adjust = OF_GROUPS_OR_SPLIT),
  stochasticity_ratio = list(p_adjust = OF_GROUPS_OR_SPLIT),
  mantel_correlogram  = list(split_adjust = PROGRESSIVE_SPLIT),
  phylo_signal        = list(split_adjust = PROGRESSIVE_SPLIT),
  mantel             = list(p_adjust = list(when = list(when_set('split')))),
  mantel_partial     = list(p_adjust = list(when = list(when_set('split')))),
  ancom              = list(p_adjust = arg('choice', choices = c('BH', 'holm', 'bonferroni', 'BY', 'fdr', 'none')),
                            split_adjust = list(default = 'level', note = 'ANCOM decides within each level: "all" is an error.')),
  assoc_network      = list(alpha = ALPHA_LEFT_OPEN),
  assoc_pairs        = list(alpha = ALPHA_LEFT_OPEN),
  assoc_network_diff = list(alpha = ALPHA_LEFT_OPEN),
  forward_select     = list(alpha = ALPHA_LEFT_OPEN),
  generalized_unifrac = list(alpha = PROB),
  beta_partition_multi = list(n_draws = list(when = list(when_set('n_sites')))),
  composition_power  = list(theta = list(when = list(when_set('pi')))),
  conqur             = list(n_folds = arg('integer', min = 3)),
  conqur_tune        = list(n_folds = arg('integer', min = 3)),
  diablo_tune        = list(n_folds = INT2),
  splsda_tune        = list(n_folds = INT2),
  dmm                = list(n_starts = INT1, tol = NUM0),
  mds                = list(max_iters = INT0, tol = NUM0),
  nmds               = list(max_iters = INT0, tol = NUM0),
  ctf                = list(tol = NUM0, n_starts = INT1, n_axes = UP_TO_10_AXES),
  rpca               = list(tol = NUM0, n_axes = UP_TO_10_AXES),
  rpca_joint         = list(n_axes = UP_TO_10_AXES),
  rpca_phylo         = list(tol = NUM0, n_axes = UP_TO_10_AXES),
  metagenomeseq_zig  = list(tol = NUM0),
  enterotype         = list(n_types = arg('integer', min = 2, max_n = NA)),
  maaslin3           = list(n_draws = arg('integer', min = 2, max = 1e7)),
  mntd_ses           = list(null_model = arg('choice', choices = c('taxa_labels', 'richness', 'frequency', 'sample_pool', 'phylogeny_pool', 'independent_swap', 'trial_swap'))),
  permanova_power    = list(permutations = INT1),
  species_pool_accumulation = list(permutations = arg('integer', min = 1, forms = c('integer', 'matrix'))),
  hill_extrapolation = list(n_bootstraps = INT0),
  hill_standardize   = list(n_bootstraps = INT0),
  umap               = list(n_neighbors = INT2, n_epochs = INT0),
  largevis           = list(
    perplexity  = arg('number', min = 1, note = 'Less than `n_neighbors`.'),
    n_neighbors = arg('integer', min = 2, note = 'More than `perplexity`; best 3 times it.'),
    n_epochs    = INT0 ),
  pacmap             = list(n_iters = arg('integer', min = 0, max_n = 3)),
  plot_mieco_ancombc_dunnett = list(digits = INT0),
  plot_mieco_ancombc_pairwise = list(digits = INT0),
  plot_mieco_variation_array = list(digits = INT0),
  plot_mieco_varpart = list(digits = INT0),
  plot_mieco_varpart_hierarchical = list(digits = INT0, percent = LGL),
  list_metrics       = list(div = arg('choice', choices = FORMALS)),
  list_gradients     = list(kind = arg('choice', choices = c('sequential', 'diverging'), max_n = 2L)),
  ancombc            = list(pseudocount = NUM0),
  ancombc2           = list(pseudocount = NUM0),
  log_ratio          = list(pseudocount = NUM0),
  vlr                = list(pseudocount = NUM0),
  rho_p              = list(pseudocount = NUM0),
  phi_s              = list(pseudocount = NUM0),
  variation_array    = list(pseudocount = NUM0),
  mmuphin            = list(pseudocount = NUM0),
  first_differences  = list(pseudocount = NUM0),
  secom_pearson      = list(pseudocount = NUM0),
  secom_spearman     = list(pseudocount = NUM0),
  secom_dcor         = list(pseudocount = NUM0),
  balance            = list(pseudocount = NUM0),
  mantel_regression  = list(alpha = arg('number', min = 0, max = 1, when = list(when_is('backward', TRUE)))),
  feature_volatility = list(n_features = INT1, importance = arg('choice', choices = c('impurity', 'permutation')),
                            '...' = arg('dots', r_only = TRUE, via = 'random_forest', default = list(n_folds = 0L),
                                        choices = c('max_features', 'min_samples_leaf', 'min_samples_split', 'max_depth', 'criterion', 'max_samples', 'n_folds', 'keep_forest')))
)

# Methods without a model of the samples need `data` for `split` alone.
for (fn in c('ca', 'dca', 'diffusion_map', 'dpcoa', 'isomap', 'largevis', 'mds', 'nmds', 'pacmap', 'pca', 'pcoa', 'phate',
             'rpca', 'rpca_phylo', 'tsne', 'umap',
             'rarefaction_curve', 'assoc_cohesion', 'beta_partition', 'beta_partition_multi', 'procrustes', 'procrustes_test'))
  FN_PARAMS_CHECKED[[fn]]$data <- list(when = list(when_set('split')))
for (fn in names(FN_PARAMS_CHECKED))
  for (nm in names(FN_PARAMS_CHECKED[[fn]]))
    FN_PARAMS[[fn]][[nm]] <- FN_PARAMS_CHECKED[[fn]][[nm]]



#------------------------------------------------------------------------------
# The normalizations of the functions that take only some of list_norms():
# their `norm`'s choices are those rows (`subset`), in the registry's order.
# A norm that a function refuses only with some other setting is a rule
# (FN_RULES) instead. Checked by tests/full/{build,validation}/test-schema_choices.r, which
# runs every choice offered, and every one left out, through the function.
#------------------------------------------------------------------------------
# `none` and `percent` alone: the functions that read detection limits or
# frequencies off the table's own values or relative abundances.
NORMS_PERCENT      <- c('none', 'percent')
# Each sample normalized on its own, so that new (or held-out) samples can
# be normalized as the fit's were.
NORMS_SAMPLEWISE   <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log')
NORMS_SIZE_FACTORS <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')
# All but these (a function, so that NORMS is read when the schema is built).
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
norms_but <- function (...) {
  ex <- c(...)
  function () setdiff(NORMS$id, ex)
}
# nocov end
# The norms whose values are never negative (no logs): list_norms()'s
# `negative`.
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
NORMS_NONNEG <- function () NORMS$id[!NORMS$negative]
# nocov end
# The metrics that take a `norm` and need non-negative values (METRICS
# `values` "nonneg"): they refuse the others (metric_values_check()).
# tests/full/{build,validation}/test-metric_values.r checks this list against the registry.
METRICS_NONNEG_NORM <- c(
  'binomial_deviance', 'bray', 'canberra', 'clark', 'horn', 'kulczynski',
  'motyka', 'soergel', 'wave_hedges' )

FN_NORMS <- c(stats::setNames(rep(list(NORMS_NONNEG), length(METRICS_NONNEG_NORM)), METRICS_NONNEG_NORM), list(
  # Abundance partitions and SIMPER's Bray-Curtis need values of at least 0.
  beta_partition       = NORMS_NONNEG,
  beta_partition_multi = NORMS_NONNEG,
  bray_balanced        = NORMS_NONNEG,
  bray_gradient        = NORMS_NONNEG,
  soergel_balanced     = NORMS_NONNEG,
  soergel_gradient     = NORMS_NONNEG,
  simper               = NORMS_NONNEG,
  decontam             = NORMS_PERCENT,
  decontam_not         = NORMS_PERCENT,
  plot_frequency       = NORMS_PERCENT,
  plot_abundance       = c('percent', 'clr'),
  combat               = c('none', 'clr', 'log'),
  niche_breadth        = c('none', 'percent', 'chord', 'hellinger', 'binary'),
  niche_breadth_test   = c('none', 'percent', 'chord', 'hellinger', 'binary'),
  size_factors         = c('none', 'percent', NORMS_SIZE_FACTORS),
  # The DA models: their own normalizations.
  deseq2               = NORMS_SIZE_FACTORS,
  deseq2_lrt           = NORMS_SIZE_FACTORS,
  edger                = c('none', NORMS_SIZE_FACTORS),
  edger_exact          = c('none', NORMS_SIZE_FACTORS),
  edger_lrt            = c('none', NORMS_SIZE_FACTORS),
  limma_voom           = c('none', NORMS_SIZE_FACTORS),
  metagenomeseq        = c('percent', NORMS_SIZE_FACTORS),
  maaslin2             = c('none', 'percent', 'clr', 'css', 'tmm'),
  maaslin3             = c('none', 'percent', 'rclr'),
  da_lm                = norms_but('chisq'),
  da_ttest             = norms_but('chisq'),
  da_wilcoxon          = norms_but('chisq'),
  limma                = norms_but('chisq'),
  # A covariance of the features: those of these norms add up to a constant
  # in every sample (the proportions to 1, clr and rclr values to 0, and
  # chi-square values weighted by the features' totals), so it is singular.
  lda                  = norms_but('percent', 'clr', 'rclr', 'chisq'),
  mahalanobis_distance = norms_but('percent', 'clr', 'rclr', 'chisq'),
  # Models that predict new samples, or score held-out ones.
  elastic_net          = NORMS_SAMPLEWISE,
  feature_volatility   = NORMS_SAMPLEWISE,
  random_forest        = NORMS_SAMPLEWISE,
  splsda_tune          = NORMS_SAMPLEWISE,
  diablo_tune          = NORMS_SAMPLEWISE ))

for (fn in names(FN_NORMS))
  FN_PARAMS[[fn]]$norm <- arg('choice', from = 'norms', subset = FN_NORMS[[fn]])
# DESeq2's own way, which is no normalization of the registry.
for (fn in c('deseq2', 'deseq2_lrt'))
  FN_PARAMS[[fn]]$norm <- arg('choice', choices = c(FN_NORMS[[fn]], 'iterate'))
# Only the abundance indices normalize (FN_RULES says so too).
for (fn in c('beta_partition', 'beta_partition_multi'))
  FN_PARAMS[[fn]]$norm$when <- list(when_is('index', 'bray', 'ruzicka'))
# Only the correlation indices can be negative (FN_RULES says so too).
FN_PARAMS$indicator_species$negative <- list(when = list(when_is('index', 'r', 'r_g')))

# The wrappers' own `norm` (beta_div() normalizes, then calls the metric):
# a metric that takes only some norms refuses the others, by rule, one
# rule per metric, with `why`, the reason (rule_problems() adds it to the
# message).
BETA_METRIC_NORMS <- c(METRICS_NONNEG_NORM, 'bray_balanced', 'bray_gradient', 'soergel_balanced',
                       'soergel_gradient', 'mahalanobis_distance')
# `rarefied`: rarefied samples all add up to the depth, so the Mahalanobis
# distance of their counts (`norm = "none"`) is singular too.
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
beta_norm_rules <- function (rarefied = FALSE) {
  lapply(BETA_METRIC_NORMS, function (m) {
    ids <- FN_NORMS[[m]]
    if (is.function(ids)) ids <- ids()
    if (rarefied && m == 'mahalanobis_distance') ids <- setdiff(ids, 'none')
    list(when    = list(when_is('metric', m)),
         forbids = list(when_is('norm', setdiff(NORMS$id, ids))),
         why     = metric_norm_why(m))
  })
}
# nocov end
FN_RULES$beta_div          <- c(FN_RULES$beta_div, beta_norm_rules())
FN_RULES$beta_div_rarefied <- c(FN_RULES$beta_div_rarefied, beta_norm_rules(rarefied = TRUE))



#------------------------------------------------------------------------------
# The plots that each argument of a drawing function is for, where it isn't
# every plot of the kind: a `when` on `type`, which mieco_schema() reads to
# list, under each plot_*() function, only the arguments of that plot. From
# the arguments' help, and checked by tests/full/{build,validation}/test-mieco_schema.r: an
# argument listed for a plot is one the plot reads.
#------------------------------------------------------------------------------
DA_COEF <- c('volcano', 'effect', 'ma', 'forest', 'rank', 'dotchart')
DA_PLOT_ARGS <- list(
  numerator = 'rank', denominator = 'rank', conf_level = 'forest', n_features = 'forest',
  labels = c('volcano', 'effect', 'ma', 'rank'),
  covariate = DA_COEF, model = DA_COEF, shrunk = DA_COEF )

# The arguments of plot_mieco_ord() that the drawing functions which draw an
# ordination of their own (coinertia(), procrustes_test()) pass on to it.
ORD_SCATTER_ARGS <- list(
  groups = 'scatter', data = 'scatter', axes = 'scatter', target = 'scatter', legend = 'scatter',
  col = 'scatter', pch = 'scatter', ellipses = 'scatter', conf_level = 'scatter',
  hulls = 'scatter', spiders = 'scatter', fill = 'scatter' )

PLOT_ARG_PLOTS <- list(
  alpha_test    = list(p_max = 'box', letters = 'box'),
  alpha_gam     = list(p_max = 'box', letters = 'box'),
  stochasticity_ratio = list(p_max = 'box', col = 'bar'),
  indicator_species = list(col = 'heatmap'),
  icamp         = list(group = 'heatmap', n_bins = 'heatmap', col = 'heatmap'),
  titan         = list(filter = 'curve', n_features = 'forest'),
  ord = list(
    numerator = 'rank', denominator = 'rank', axes = c('scatter', 'rank', 'curve'),
    loadings = c('scatter', 'rank'), legend = c('scatter', 'rank', 'curve'), arrows = 'scatter',
    groups = c('scatter', 'curve'), data = c('scatter', 'curve'), biplot = 'scatter', centroids = 'scatter',
    target = 'scatter', col = c('scatter', 'curve'), pch = 'scatter', scaling = 'scatter', links = 'scatter',
    ellipses = 'scatter', conf_level = 'scatter', hulls = 'scatter', spiders = 'scatter',
    fill = 'scatter' ),
  coinertia       = ORD_SCATTER_ARGS,
  procrustes_test = ORD_SCATTER_ARGS,
  dist          = list(groups = 'heatmap', data = 'heatmap', col = 'heatmap', key = 'heatmap'),
  network       = list(layout = 'network', isolated = 'network', curved = 'network'),
  random_forest = list(n_features = 'bar', importance = 'bar', col = 'heatmap'),
  varpart_hierarchical = list(percent = 'bar', digits = 'venn', layout = 'venn', shape = 'venn', loss = 'venn'),
  shared_features = list(layout = 'venn', shape = 'venn', loss = 'venn'),
  types         = list(n_features = 'bar'),
  species_accumulation = list(ci = 'curve', legend = 'curve', col = 'curve', group = 'box'),
  core_features = list(group = 'detection', n_features = c('detection', 'groups'), col = c('detection', 'groups')),
  core_occupancy = list(neutral = 'occurrence'),
  lefse         = list(layout = 'tree', n_features = 'bar'),
  dbmem         = list(coords = 'map', mems = 'map'),
  diablo        = list(axes = c('scatter', 'variables'), axis = c('diablo', 'bar', 'circos'),
                       cutoff = 'circos') )

# The DA kinds' drawing functions, and the arguments of DA_PLOT_ARGS each
# takes.
DA_KIND_ARGS <- list(
  ancombc           = c('covariate', 'labels', 'n_features', 'conf_level'),
  da_lm             = c('covariate', 'labels', 'n_features'),
  da_table          = c('covariate', 'labels'),
  da_ttest          = c('labels', 'n_features'),
  da_wilcoxon       = 'labels',
  deseq2            = c('covariate', 'labels', 'n_features', 'shrunk', 'conf_level'),
  dirmult_lm        = c('covariate', 'labels', 'n_features', 'conf_level'),
  dirmult_ttest     = c('labels', 'n_features'),
  edger             = c('covariate', 'labels'),
  edger_exact       = c('covariate', 'labels'),
  edger_lrt         = c('covariate', 'labels'),
  fastancom         = c('covariate', 'labels', 'n_features', 'conf_level'),
  limma             = c('covariate', 'labels', 'n_features'),
  limma_voom        = c('covariate', 'labels', 'n_features'),
  linda             = c('covariate', 'labels', 'n_features', 'conf_level'),
  maaslin2          = c('covariate', 'labels', 'n_features', 'conf_level'),
  maaslin3          = c('covariate', 'model', 'labels', 'n_features', 'conf_level'),
  metagenomeseq     = c('labels', 'n_features', 'conf_level'),
  metagenomeseq_zig = c('covariate', 'labels', 'n_features', 'conf_level'),
  corncob           = c('covariate', 'model', 'labels', 'n_features', 'conf_level'),
  rademu            = c('covariate', 'labels', 'n_features') )
for (k in names(DA_KIND_ARGS))
  PLOT_ARG_PLOTS[[k]] <- DA_PLOT_ARGS[c('numerator', 'denominator', DA_KIND_ARGS[[k]])]
PLOT_ARG_PLOTS$fastancom$n_features <- c('forest', 'dotchart')

for (k in names(PLOT_ARG_PLOTS)) {
  fn <- paste0('plot_mieco_', k)
  for (nm in names(PLOT_ARG_PLOTS[[k]])) {
    over <- FN_PARAMS[[fn]][[nm]]
    if (is.null(over)) over <- list()
    over$when <- c(over$when, list(when_is('type', PLOT_ARG_PLOTS[[k]][[nm]])))
    FN_PARAMS[[fn]][[nm]] <- over
  }
}
rm(fn, nm, k, over)



#------------------------------------------------------------------------------
# Arguments of drawing functions whose choices are in the result drawn: the
# distinct values of a column of as.data.frame(x) (`choices_in`), or, where
# CHOICES_PART names one, of as.data.frame(x, part = ) (`choices_part`); or
# the columns of as.data.frame(x) but some (`choices_not`, from CHOICES_NOT).
# tests/full/{build,validation}/test-result_contract.r checks them against each
# kind's probe result, and that every argument that picks among what a result
# holds has one of these fields, or `choices_attr`.
#------------------------------------------------------------------------------
CHOICES_IN <- c(
  stats::setNames(rep(list(c(covariate = 'covariate')), sum(vapply(DA_KIND_ARGS, function (a) 'covariate' %in% a, logical(1)))),
                  names(DA_KIND_ARGS)[vapply(DA_KIND_ARGS, function (a) 'covariate' %in% a, logical(1))]),
  list(
    da_sensitivity    = c(covariate = 'covariate'),
    simper            = c(pairs = 'pair'),
    alpha_test        = c(metric = 'metric'),
    alpha_gam         = c(metric = 'metric'),
    alpha_clme        = c(metric = 'metric'),
    icamp             = c(group = 'group'),
    rarefaction_curve = c(metric = 'metric'),
    hill_extrapolation = c(q = 'q', samples = 'sample'),
    species_pool_accumulation = c(estimators = 'estimator', group = 'group'),
    species_accumulation = c(group = 'group'),
    abundance_classes = c(group = 'group'),
    core_features     = c(group = 'group'),
    neutral_model     = c(group = 'group'),
    ord_surface       = c(variable = 'variable'),
    feature_volatility = c(feature = 'feature'),
    ord               = c(numerator = 'feature', denominator = 'feature', links = 'feature'),
    diablo            = c(blocks = 'block') ) )
CHOICES_PART <- list(icamp = c(group = 'bins'), ord = c(numerator = 'loadings', denominator = 'loadings', links = 'loadings'))
CHOICES_NOT  <- list(
  niche_breadth     = list(index   = c('group', 'feature', 'total')),
  first_differences = list(feature = c('sample', 'subject', 'state_from', 'state')) )
# The features of a log ratio, of every differential abundance rank plot.
for (k in names(DA_KIND_ARGS))
  CHOICES_IN[[k]] <- c(CHOICES_IN[[k]], numerator = 'feature', denominator = 'feature')

for (k in union(names(CHOICES_IN), names(CHOICES_NOT))) {
  fn <- paste0('plot_mieco_', k)
  for (nm in union(names(CHOICES_IN[[k]]), names(CHOICES_NOT[[k]]))) {
    over <- FN_PARAMS[[fn]][[nm]]
    if (is.null(over)) over <- list()
    if (nm %in% names(CHOICES_IN[[k]]))   over$choices_in   <- CHOICES_IN[[k]][[nm]]
    if (nm %in% names(CHOICES_PART[[k]])) over$choices_part <- CHOICES_PART[[k]][[nm]]
    if (nm %in% names(CHOICES_NOT[[k]]))  over$choices_not  <- CHOICES_NOT[[k]][[nm]]
    FN_PARAMS[[fn]][[nm]] <- over
  }
}
rm(fn, nm, k, over)

# Arguments of drawing functions whose choices are the names of an
# attribute of the result drawn (`choices_attr`): the settings that
# da_sensitivity() varied, which no column of its table lists (`parameter`
# has "base" and "crossed"); and the maps that dbmem() made. Checked by
# tests/full/{build,validation}/test-result_contract.r.
CHOICES_ATTR <- list(da_sensitivity = c(parameter = 'settings'), dbmem = c(mems = 'values'))

for (k in names(CHOICES_ATTR)) {
  fn <- paste0('plot_mieco_', k)
  for (nm in names(CHOICES_ATTR[[k]])) {
    over <- FN_PARAMS[[fn]][[nm]]
    if (is.null(over)) over <- list()
    over$choices_attr <- CHOICES_ATTR[[k]][[nm]]
    FN_PARAMS[[fn]][[nm]] <- over
  }
}
rm(fn, nm, k, over)



#------------------------------------------------------------------------------
# What NULL does (an argument's `null`), where the help text has no sentence
# that says (more than "Default: `NULL`"). By argument name, or by
# "fn$name" for one function's (a drawing function's: plot_mieco_<kind>).
# tests/full/{build,validation}/test-result_contract.r checks that every argument that takes
# NULL says what it does.
#------------------------------------------------------------------------------
NULL_NOTES <- list(
  'list_gradients$kind'           = 'Both kinds.',
  annotations    = 'No colour bars.',
  axis           = 'Component 1 (for `plot_circos()`, every component).',
  basis          = 'From `tree`, else from clustering the log-ratio variances (Ward linkage).',
  batch          = 'An error: the batches must be given.',
  'batch_correct$batch'   = 'An error, except for `percentile_norm`, whose samples are then one batch.',
  'percentile_norm$batch' = 'All the samples are one batch.',
  beta_nti       = 'Computed from `counts`.',
  blocks         = 'All the blocks.',
  clade_labels   = 'Depths 2 to 5 for a `lefse()` tree; otherwise none.',
  clust          = 'Not clustered: the features stay in their input order.',
  col            = 'The built-in colors.',
  conc           = 'No frequency test.',
  coords         = 'An error for the map, which needs them.',
  counts         = 'Not given.',
  covariate      = 'The covariate of the term of interest, else the first one.',
  data           = 'No metadata: variables are given as values, one per sample, not as column names.',
  denominator    = 'Nothing highlighted.',
  depth          = 'Not given.',
  x_max          = 'No limit: the largest x.',
  depths         = 'With `counts`: each group\'s depths in the pilot.',
  div            = 'Alpha and beta diversity metrics both.',
  effect_size    = 'Estimated from the pilot values, `x`.',
  estimators     = 'All the estimators.',
  feature        = 'The first feature.',
  feature_groups = 'No feature groups.',
  folds          = 'Random folds, from `n_folds` and `seed`.',
  formula        = 'Not given: the model is `groups`.',
  given          = 'Nothing adjusted for.',
  group          = 'The first group.',
  groups         = 'No groups.',
  lambda         = 'The path that `n_lambdas` and `lambda_min_ratio` make.',
  load_sd        = 'Not given (it is needed with `load`).',
  mems           = 'The first four MEMs (or as many as there are).',
  metric         = 'The first metric of the result.',
  n_axes         = 'The number of groups.',
  n_features     = 'The 12 most abundant features; with `feature_groups`, the 4 most abundant of each group.',
  neg            = 'No negative controls: no prevalence test.',
  nm             = 'No names.',
  nodes          = 'The last coefficient, for every pattern.',
  numerator      = 'Nothing highlighted.',
  pairs          = 'All the pairs.',
  parameter      = 'The first numeric setting varied (the heatmap shows every run).',
  patterns       = 'Two patterns: increasing and decreasing across the levels.',
  pch            = 'Open circles; filled circles with groups.',
  pi             = 'Estimated from `counts`.',
  plots          = 'Samples are permuted, not whole plots.',
  power          = 'Power at the sizes given; no smallest size solved for.',
  q              = 'The first order of the result.',
  rc_bray        = 'Computed from `counts`.',
  samples        = 'All the samples.',
  scaling        = 'The method\'s own scaling, as stored in the result.',
  states         = 'Only for `measure = "mean"`; the other measures need the times.',
  taxa_dm        = 'The features\' distances come from `tree`.',
  term           = 'The first term of `formula`.',
  theta          = 'Estimated from `counts`.',
  times          = 'One rarefaction, returned as a table (not a list).',
  tree           = 'Taken from `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or its `tree` attribute) where a tree is needed.',

  'alpha_power$groups'            = 'No pilot groups: the analytic route, from `effect_size`.',
  'composition_power$groups'      = 'Needed with `counts`.',
  'composition_power$depths'      = 'With `counts`: each group\'s depths in the pilot (needed with `pi`).',
  'assoc_network_compare$groups'  = 'Needed with `counts`.',
  'assoc_network_robustness$counts' = 'Not needed, apart from `weighted = TRUE`.',
  'enterotype$counts'             = 'With distances: no profiles of the types.',
  'envfit$counts'                 = 'Only the variables of `data` are fitted.',
  'envfit$formula'                = 'Every column of `data` but those that can\'t say anything about the samples.',
  'phylo_signal$data'             = 'The sample metadata of `counts` (a phyloseq, rbiom or SummarizedExperiment object); otherwise an error.',
  'phylo_signal$formula'          = 'Every numeric column of `data` that varies among the samples.',
  'fastancom$term'                = 'The formula\'s only term.',
  'alpha_gam$term'                = 'The formula\'s first parametric term, when it is a variable.',
  'alpha_clme$term'               = 'The formula\'s first term, when it is a variable.',
  'alpha_clme$nodes'              = 'Umbrellas and valleys: every level between the first and the last, each a pattern of its own; trees: the first level.',
  'hill_standardize$coverage'     = 'With no `depth` either: the smallest coverage the samples reach at twice their size.',
  'hill_standardize$depth'        = 'Standardized to a coverage instead.',
  'feast$depth'                   = 'No rarefaction.',
  'count_ord$groups'              = 'No variables: an unconstrained ordination.',
  'dist_ord$groups'               = 'No variables: an unconstrained ordination.',
  'plot_mieco_ancombc$covariate'  = 'The first covariate other than the intercept.',
  'plot_mieco_da_table$covariate' = 'The first covariate.',
  'plot_mieco_fastancom$covariate' = 'The term\'s global test, else the first comparison.',
  'plot_mieco_ord$groups'         = 'No groups: one colour, and no legend.',
  'plot_mieco_dist$groups'        = 'No groups: the samples in their own order.',
  'plot_mieco_rarefaction_curve$groups' = 'No groups: grey curves, without group medians or a legend.',
  'plot_mieco_beta_partition$groups' = 'No groups: every pair grey.',
  'plot_tree$groups'              = 'For a `philr()` result, each balance\'s mean over all samples.',
  'plot_ternary$groups'           = 'Samples mode: one colour and one ellipse for all. Features mode needs groups.',
  'plot_ternary$pch'              = 'Open circles; filled circles with groups and in features mode.' )



#------------------------------------------------------------------------------
# Arguments of a kind's drawing function that only the results of some
# methods use (an argument's `methods`): the ids of the dist_ord() and
# count_ord() methods whose results hold what the argument draws. An
# ordination's `biplot` draws its `biplot` attribute (the constraints of
# a constrained ordination), `centroids` its `centroids` (those, and the
# groups of a supervised one), `links` joins features in a covariance
# biplot (whose features carry loadings in the clr space), `scaling`
# rescales the biplots of ORD_PCA_FAMILY and ORD_VEGAN_FAMILY, and `target`
# draws the `target` of procrustes(), which is no method of the two
# wrappers: its own name stands for it. `arrows` takes the ord_biplot() of an ordination, which
# refuses the embeddings (ORD_BIPLOT_EMBEDDINGS). Checked by
# tests/full/validation/test-schema_needs.r against each method's result.
#
# `<kind>:<plot>` is for one of the kind's plots (read by schema_param()):
# an ordination's plot_curve() draws ctf()'s trajectories, which take
# these, or rpca_joint()'s cross-validation error, which doesn't.
#------------------------------------------------------------------------------
PLOT_ARG_METHODS <- list(
  ord = list(
    biplot    = c('dbrda', 'capscale', 'rda', 'cca'),
    centroids = c('dbrda', 'capscale', 'rda', 'cca', 'plsda', 'splsda', 'oplsda'),
    links     = ORD_PCA_FAMILY,
    scaling   = c(ORD_PCA_FAMILY, ORD_VEGAN_FAMILY),
    target    = 'procrustes',
    arrows    = c('capda', 'capscale', 'dbrda', 'mds', 'nmds', 'pcoa',
                  'ca', 'cca', 'dca', 'dpcoa', 'lda', 'oplsda', 'pca', 'plsda', 'rda',
                  'rpca', 'rpca_phylo', 'splsda') ),
  'ord:curve' = list(groups = 'ctf', data = 'ctf', axes = 'ctf', legend = 'ctf', col = 'ctf') )

for (k in grep(':', names(PLOT_ARG_METHODS), fixed = TRUE, value = TRUE, invert = TRUE)) {
  fn <- paste0('plot_mieco_', k)
  for (nm in names(PLOT_ARG_METHODS[[k]])) {
    over <- FN_PARAMS[[fn]][[nm]]
    if (is.null(over)) over <- list()
    over['methods'] <- list(PLOT_ARG_METHODS[[k]][[nm]])
    FN_PARAMS[[fn]][[nm]] <- over
  }
}
rm(fn, nm, k, over)

# plot_abundance() orders the samples by distances it computes from the
# counts alone, so its metrics are those that need no tree.
FN_PARAMS$plot_abundance$metric <- arg('choice', from = 'metrics:beta', subset = function () {
  ids <- list_metrics(div = 'beta', val = 'id')
  ids[!vapply(ids, function (id) any(c('tree', 'taxa_dm') %in% names(formals(get(id)))), NA)]
})



#------------------------------------------------------------------------------
# What the functions need of the data, from their own checks (stop_input()),
# and verified by data-raw/schema_needs.r and tests/full/validation/test-schema_needs.r,
# which run each function on data that fail one need at a time.
#
# FN_NEEDS: needs that are not about an argument (an entry's `needs`, with
# `values` from its `count_values` or `input`, and `tree` from its
# registry's `tree` or `phylo` column): `tree`, `min_samples`,
# `min_features`, `more_samples_than_features`. A method's are its
# registry choice's too.
#
# DATA_RULES: rules (as FN_RULES) whose conditions are about the data, on
# the argument that names a column of `data`: its class, its levels, the
# samples in each, its missing values. mieco_schema() gives a function
# both its FN_RULES and its DATA_RULES, as `rules`; a wrapper applies its
# method's (method_rules()).
#------------------------------------------------------------------------------
FN_NEEDS <- list(
  # Their covariances: proportions are collinear (each sample adds up to 1).
  lda                  = list(more_samples_than_features = TRUE, values = c('counts', 'abundances')),
  mahalanobis_distance = list(more_samples_than_features = TRUE, values = c('counts', 'abundances')),
  neutral_model        = list(min_samples = 2L),
  core_occupancy       = list(min_samples = 2L),
  # A tree of the features (or, for those that take one, `taxa_dm`): those
  # that take one but no registry choice that says so.
  mpd_ses              = list(tree = TRUE),
  mntd_ses             = list(tree = TRUE),
  assembly_processes   = list(tree = TRUE),
  icamp                = list(tree = TRUE),
  beta_nti             = list(tree = TRUE),
  phylo_signal         = list(tree = TRUE),
  philr                = list(tree = TRUE) )

# Categorical groups: a method of two groups reads numbers as levels, and
# refuses as many.
CATEGORICAL <- list(list(requires = list(when_class('groups', 'categorical'))))
# A test of two groups: `groups` of exactly two levels, unless `contrast`
# picks two (or `pairwise` compares every pair, or with `split`, where each
# level may have two of its own).
TWO_GROUPS          <- c(CATEGORICAL, list(list(requires = list(when_levels('groups', 2)))))
TWO_GROUPS_CONTRAST <- c(CATEGORICAL, list(list(when = list(when_null('contrast'), when_null('split')), requires = list(when_levels('groups', 2)))))
TWO_GROUPS_PAIRWISE <- list(list(when = list(when_null('contrast'), when_is('pairwise', FALSE), when_null('split')),
                                 requires = list(when_levels('groups', 2))))
# An outcome of two classes, or numbers.
TWO_CLASSES <- list(
  list(requires = list(when_max_levels('y', 2), when_min_levels('y', 2))),
  list(when = list(when_is('family', 'gaussian')), requires = list(when_class('y', 'numeric'))) )
# Longitudinal: every sample paired with its subject's others.
# nocov start: run when the package is built, to make the schema's tables (before covr traces)
NO_MISSING <- function (...) list(list(requires = lapply(c(...), when_complete)))
# nocov end

DATA_RULES <- list(
  alpha_wilcoxon     = TWO_GROUPS_PAIRWISE,
  alpha_ttest        = TWO_GROUPS_PAIRWISE,
  alpha_clme         = list(
    list(requires = list(when_ordered('groups'), when_ordered('term'), when_min_levels('groups', 2), when_min_levels('term', 2))),
    list(when = list(when_is('var_equal', FALSE)),
         requires = list(when_min_per_level('groups', 2), when_min_per_level('term', 2))),
    # An umbrella's or valley's node, unless given, is a level between the
    # first and the last.
    list(when = list(when_some('patterns', 'umbrella', 'valley'), when_null('nodes')),
         requires = list(when_min_levels('groups', 3), when_min_levels('term', 3))) ),
  edger_exact        = TWO_GROUPS_CONTRAST,
  metagenomeseq      = TWO_GROUPS_CONTRAST,
  oplsda             = TWO_GROUPS,
  lda                = list(list(requires = list(when_levels_below('groups', 1)))),
  lefse              = list(list(requires = list(when_min_levels('groups', 2))),
                            list(when = list(when_null('split')), requires = list(when_levels_below('groups', 'boot_fraction')))),
  alpha_power        = list(
    list(requires = list(when_class('groups', 'categorical'))),
    list(when = list(when_is('test', 'alpha_ttest', 'alpha_wilcoxon'), when_null('split')), requires = list(when_levels('groups', 2))),
    # Resampling (the tests without a closed form, or `analytic = FALSE`)
    # draws studies of up to one sample fewer than the smallest group.
    list(when = list(when_auto('sizes'), when_null('split'), when_any(when_is('analytic', FALSE), when_is('test', 'alpha_wilcoxon', 'alpha_kruskal'))),
         requires = list(when_min_per_level('groups', 3))) ),
  permanova_power    = list(
    list(requires = list(when_class('groups', 'categorical'))),
    list(when = list(when_auto('sizes'), when_is('replace', FALSE), when_null('split')), requires = list(when_min_per_level('groups', 3))) ),
  coda_lasso         = TWO_CLASSES,
  coda_lasso_pairwise = TWO_CLASSES,
  elastic_net        = TWO_CLASSES,
  permanova          = list(
    list(when = list(when_set('plots')), requires = list(when_min_levels('plots', 2))),
    # (With `split`, each level of it has plots of its own.)
    list(when = list(when_set('plots'), when_null('split')),
         requires = list(when_constant_within('groups', 'plots'), when_constant_within('formula', 'plots'))) ),
  principal_response_curves = list(
    list(when = list(when_set('plots')),
         requires = list(when_constant_within('treatment', 'plots'))) ),
  neutral_model      = list(list(when = list(when_set('groups'), when_null('split')), requires = list(when_min_per_level('groups', 2)))),
  ctf                = list(list(requires = list(when_min_levels('subjects', 2), when_min_levels('states', 2)))),
  first_differences  = NO_MISSING('subjects', 'states'),
  first_distances    = NO_MISSING('subjects', 'states'),
  nmit               = NO_MISSING('subjects'),
  envfit             = list(list(when = list(when_is('na.rm', FALSE)), requires = list(when_complete('data')))) )
