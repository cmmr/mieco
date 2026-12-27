# The semantics of mieco_schema()'s conditions (an argument's `when`, a
# rule's `when` and elements), as test vectors: inst/schema/conditions.json,
# for programs that evaluate them themselves, such as atima's JavaScript.
# Each case is a condition, the arguments' values (given or default, by
# name), a summary of the data (as mieco_data() makes it, or {}), and
# whether the condition holds, as mieco's own evaluator (the core's: core_condition(), tests/full/helper.r)
# says. Run by hand from the package root with mieco installed;
# tests/full/build/test-schema_conditions.r checks the file against the
# evaluator, and that it covers every kind of condition.

library(mieco)
ns <- asNamespace('mieco')
attach(ns, name = 'mieco_internals')
rm(list = '.__NAMESPACE__.', envir = as.environment('mieco_internals'))  # (see tests/tinytest.r)
source('tests/full/helper.r')
for (nm in grep('^when_', ls(schema_source_env()), value = TRUE)) assign(nm, schema_source_env()[[nm]])

meta <- list(
  columns = list(
    status  = list(class = 'categorical', levels = c('a', 'b'), n = c(6, 6), n_missing = 0),
    site    = list(class = 'categorical', levels = c('x', 'y', 'z'), n = c(5, 5, 1), n_missing = 1),
    age     = list(class = 'numeric', n_distinct = 12, n_missing = 0),
    dose    = list(class = 'numeric', n_distinct = 2, n_missing = 0),
    weight  = list(class = 'numeric', n_missing = 0),
    subject = list(class = 'categorical', levels = c('s1', 's2', 's3', 's4'), n = c(3, 3, 3, 3), n_missing = 0,
                   constant = 'status') ),
  n_samples = 12 )
nodata <- structure(list(), names = character(0))

case <- function (name, condition, values = list(), data = nodata)
  list(name = name, condition = condition, values = values, data = data)

cases <- list(

  # Values.
  case('is: one of the values', when_is('test', 'linda', 'deseq2'), list(test = 'deseq2')),
  case('is: none of them', when_is('test', 'linda', 'deseq2'), list(test = 'ancom')),
  case('is: a logical', when_is('pairwise', TRUE), list(pairwise = TRUE)),
  case('is: a logical, other', when_is('pairwise', TRUE), list(pairwise = FALSE)),
  case('is: a number', when_is('margin', 1L), list(margin = 1)),
  case('is: no value', when_is('test', 'linda'), list(test = NULL)),
  case('is: several values given', when_is('metric', 'bray'), list(metric = c('bray', 'jaccard'))),
  case('some: one of several values', when_some('patterns', 'umbrella', 'valley'), list(patterns = c('increasing', 'valley'))),
  case('some: one value', when_some('patterns', 'umbrella', 'valley'), list(patterns = 'umbrella')),
  case('some: none of them', when_some('patterns', 'umbrella', 'valley'), list(patterns = c('increasing', 'decreasing'))),
  case('some: no value', when_some('patterns', 'umbrella', 'valley'), list(patterns = NULL)),
  case('none: none of them', when_none('patterns', 'umbrella', 'valley'), list(patterns = c('increasing', 'decreasing'))),
  case('none: one of several values', when_none('patterns', 'umbrella', 'valley'), list(patterns = c('increasing', 'valley'))),
  case('none: no value', when_none('patterns', 'umbrella', 'valley'), list(patterns = NULL)),
  case('above: more', when_above('n_neighbors', 'perplexity'), list(n_neighbors = 16, perplexity = 15)),
  case('above: as many', when_above('n_neighbors', 'perplexity'), list(n_neighbors = 15, perplexity = 15)),
  case('above: "auto"', when_above('n_neighbors', 'perplexity'), list(n_neighbors = 5, perplexity = 'auto')),
  case('above: "auto" itself', when_above('n_neighbors', 'perplexity'), list(n_neighbors = 'auto', perplexity = 50)),
  case('above: no value', when_above('n_neighbors', 'perplexity'), list(n_neighbors = NULL, perplexity = 50)),
  case('not: another value', when_not('norm', 'none'), list(norm = 'clr')),
  case('not: that value', when_not('norm', 'none'), list(norm = 'none')),
  case('not: no value', when_not('norm', 'none'), list(norm = NULL)),
  case('not_null: given', when_set('depth'), list(depth = 1000)),
  case('not_null: not given', when_set('depth'), list(depth = NULL)),
  case('not_null: absent', when_set('depth'), list()),
  case('is_null: not given', when_null('contrast'), list(contrast = NULL)),
  case('is_null: given', when_null('contrast'), list(contrast = c('a', 'b'))),
  case('min: at it', when_min('lfc_threshold', 0), list(lfc_threshold = 0)),
  case('min: below', when_min('lfc_threshold', 0), list(lfc_threshold = -1)),
  case('min, exclusive: at it', when_min('lfc_threshold', 0, exclusive = TRUE), list(lfc_threshold = 0)),
  case('min, exclusive: above', when_min('lfc_threshold', 0, exclusive = TRUE), list(lfc_threshold = 0.5)),
  case('max: at it', when_max('n_folds', 1), list(n_folds = 1)),
  case('max: above', when_max('n_folds', 1), list(n_folds = 5)),
  case('max, exclusive: at it', when_max('n_folds', 1, exclusive = TRUE), list(n_folds = 1)),
  case('max, exclusive: below', when_max('n_folds', 1, exclusive = TRUE), list(n_folds = 0)),
  case('min and max: within', c(when_min('alpha', 0), when_max('alpha', 1)[-1]), list(alpha = 0.5)),
  case('min and max: outside', c(when_min('alpha', 0), when_max('alpha', 1)[-1]), list(alpha = 2)),
  case('min: not a number', when_min('alpha', 0), list(alpha = 'x')),
  case('min: no value', when_min('alpha', 0), list(alpha = NULL)),
  case('any: the first holds', when_any(when_is('norm', 'clr'), when_is('metric', 'aitchison')),
       list(norm = 'clr', metric = 'bray')),
  case('any: the second holds', when_any(when_is('norm', 'clr'), when_is('metric', 'aitchison')),
       list(norm = 'percent', metric = 'aitchison')),
  case('any: none holds', when_any(when_is('norm', 'clr'), when_is('metric', 'aitchison')),
       list(norm = 'percent', metric = 'bray')),
  case('any: of other kinds', when_any(when_null('radius'), when_min('n_neighbors', 5)),
       list(radius = 0.5, n_neighbors = 2)),

  # The data: a column of `data` named by the argument, or one value per
  # sample.
  case('n_levels: the column has them', when_levels('groups', 2), list(groups = 'status'), meta),
  case('n_levels: it has more', when_levels('groups', 2), list(groups = 'site'), meta),
  case('n_levels: a numeric column, many values', when_levels('groups', 2), list(groups = 'age'), meta),
  case('n_levels: a numeric column, as many values', when_levels('groups', 2), list(groups = 'dose'), meta),
  case('n_levels: a numeric column, not counted', when_levels('groups', 2), list(groups = 'weight'), meta),
  case('n_levels: numeric values', when_levels('groups', 2), list(groups = c(1.5, 2, 1.5, 2))),
  case('n_levels: a column not described', when_levels('groups', 2), list(groups = 'other'), meta),
  case('n_levels: no data', when_levels('groups', 2), list(groups = 'site')),
  case('n_levels: no value', when_levels('groups', 2), list(groups = NULL), meta),
  case('n_levels: values', when_levels('groups', 3), list(groups = c('a', 'b', 'c', 'a')), meta),
  case('n_levels: values, with a missing one', when_levels('groups', 2), list(groups = c('a', 'b', NA, 'a'))),
  case('max_levels: fewer', when_max_levels('groups', 2), list(groups = 'status'), meta),
  case('max_levels: more', when_max_levels('groups', 2), list(groups = 'site'), meta),
  case('max_levels: numeric', when_max_levels('groups', 2), list(groups = 'age'), meta),
  case('max_levels: numeric, distinct values not counted', when_max_levels('groups', 1), list(groups = 'dose'), meta),
  case('max_levels: numeric values', when_max_levels('groups', 2), list(groups = c(1.5, 2, 3, 4))),
  case('max_levels: no value', when_max_levels('groups', 2), list(groups = NULL), meta),
  case('min_levels: enough', when_min_levels('y', 2), list(y = 'status'), meta),
  case('min_levels: too few', when_min_levels('y', 4), list(y = 'site'), meta),
  case('min_levels: numeric', when_min_levels('y', 4), list(y = 'age'), meta),
  case('min_levels: numeric, distinct values not counted', when_min_levels('y', 4), list(y = 'dose'), meta),
  case('min_levels: no value', when_min_levels('y', 2), list(y = NULL), meta),
  case('class: numeric, and it is', when_class('groups', 'numeric'), list(groups = 'age'), meta),
  case('class: numeric, and it is not', when_class('groups', 'numeric'), list(groups = 'status'), meta),
  case('class: categorical values', when_class('groups', 'categorical'), list(groups = c('a', 'b', 'a')), meta),
  case('class: numeric values', when_class('groups', 'categorical'), list(groups = c(1, 2, 3))),
  case('class: no data', when_class('groups', 'numeric'), list(groups = 'status')),
  case('class: no value', when_class('groups', 'numeric'), list(groups = NULL), meta),
  case('min_per_level: every level', when_min_per_level('groups', 2), list(groups = 'status'), meta),
  case('min_per_level: one level short', when_min_per_level('groups', 2), list(groups = 'site'), meta),
  case('min_per_level: values', when_min_per_level('groups', 2), list(groups = c('a', 'a', 'b')), meta),
  case('min_per_level: numeric', when_min_per_level('groups', 2), list(groups = 'age'), meta),
  case('min_per_level: no counts', when_min_per_level('groups', 2), list(groups = 'site'),
       list(columns = list(site = list(class = 'categorical', levels = c('x', 'y'))))),
  case('complete: no missing values', when_complete('subjects'), list(subjects = 'subject'), meta),
  case('complete: missing values', when_complete('subjects'), list(subjects = 'site'), meta),
  case('complete: values with NA', when_complete('subjects'), list(subjects = c('a', NA, 'b'))),
  case('complete: not counted', when_complete('subjects'), list(subjects = 'site'),
       list(columns = list(site = list(class = 'categorical', levels = c('x', 'y'))))),
  case('complete: of all of `data`', when_complete('data'), list(), meta),
  case('ordered: a factor', when_ordered('groups'), list(groups = 'site'),
       list(columns = list(site = list(class = 'categorical', levels = c('x', 'y'), factor = TRUE)))),
  case('ordered: categories without an order', when_ordered('groups'), list(groups = 'site'),
       list(columns = list(site = list(class = 'categorical', levels = c('x', 'y'), factor = FALSE)))),
  case('ordered: a numeric column', when_ordered('groups'), list(groups = 'dose'), meta),
  case('ordered: values', when_ordered('groups'), list(groups = c('a', 'b', 'a'))),
  case('ordered: not known', when_ordered('groups'), list(groups = 'site'),
       list(columns = list(site = list(class = 'categorical', levels = c('x', 'y'))))),
  case('ordered: no value', when_ordered('groups'), list(), meta),
  case('complete: of all of `data`, none missing', when_complete('data'), list(),
       list(columns = meta$columns[c('status', 'age')])),
  case('levels_below_samples: a share, room', when_levels_below('groups', 1), list(groups = 'site'), meta),
  case('levels_below_samples: a share, none', when_levels_below('groups', 0.25), list(groups = 'site'), meta),
  case('levels_below_samples: an argument', when_levels_below('groups', 'boot_fraction'),
       list(groups = 'site', boot_fraction = 0.67), meta),
  case('levels_below_samples: an argument, too small', when_levels_below('groups', 'boot_fraction'),
       list(groups = 'site', boot_fraction = 0.25), meta),
  case('levels_below_samples: no data', when_levels_below('groups', 1), list(groups = 'site')),
  case('levels_below_samples: numeric, too many values', when_levels_below('groups', 1), list(groups = 'age'), meta),
  case('levels_below_samples: numeric, few values', when_levels_below('groups', 1), list(groups = 'dose'), meta),
  case('levels_below_samples: numeric, not counted', when_levels_below('groups', 1), list(groups = 'weight'), meta),
  case('constant_within: the same in each', when_constant_within('groups', 'plots'), list(groups = 'status', plots = 'subject'), meta),
  case('constant_within: it changes', when_constant_within('groups', 'plots'), list(groups = 'age', plots = 'subject'), meta),
  case('constant_within: one of several changes', when_constant_within('groups', 'plots'),
       list(groups = c('status', 'age'), plots = 'subject'), meta),
  case('constant_within: not known', when_constant_within('groups', 'plots'), list(groups = 'age', plots = 'site'), meta),
  case('constant_within: no plots', when_constant_within('groups', 'plots'), list(groups = 'age', plots = NULL), meta),
  case('constant_within: a formula', when_constant_within('formula', 'plots'), list(formula = '~ status', plots = 'subject'), meta),
  case('constant_within: a formula, a term changes', when_constant_within('formula', 'plots'),
       list(formula = '~ status + age', plots = 'subject'), meta),
  case('constant_within: a formula, a condition changes', when_constant_within('formula', 'plots'),
       list(formula = '~ status + status:age + Condition(age)', plots = 'subject'), meta) )

for (i in seq_along(cases)) {
  cs <- cases[[i]]
  cases[[i]]$holds <- core_condition(cs$condition, cs$values, if (length(cs$data)) cs$data)$holds
}

dir.create('inst/schema', showWarnings = FALSE)
json <- jsonlite::toJSON(
  list(
    about = paste(
      'The semantics of the conditions of mieco_schema(): for each case, whether `condition` holds,',
      'given the arguments\' `values` (given or default, by name; absent or null: no value) and',
      '`data`, a summary of the data as mieco_data() makes it ({}: nothing known).',
      'A value that is an array has one value per sample, null for a missing one (or, for `is`, `some`',
      'and `none`, is an argument of several values).',
      'Made by data-raw/schema_conditions.r from mieco\'s own evaluator.'),
    cases = cases ),
  auto_unbox = TRUE, null = 'null', na = 'null', pretty = TRUE, digits = NA )
con <- file('inst/schema/conditions.json', 'wb')   # LF, as the repository
writeLines(json, con)
close(con)
cat(length(cases), 'cases;', sum(vapply(cases, `[[`, logical(1), 'holds')), 'hold\n')
