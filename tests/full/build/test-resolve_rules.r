# The parts of mieco_resolve() (R/mieco_resolve.r), called directly: what is
# known of a value, whether a condition holds, a rule in words, what the
# data hold instead, needs, negated conditions, and rules as problems.

bad   <- function (expr, msg) expect_error(expr, msg, fixed = TRUE, class = 'mieco_input_error')
info  <- list(
  n_samples = 10,
  columns = list(
    g = list(class = 'categorical', levels = c('u', 'v', 'w'), n = c(5, 1, 3), n_missing = 1),
    h = list(class = 'categorical', levels = 'one'),
    x = list(class = 'numeric', n_distinct = 1, n_missing = 2),
    y = list(class = 'numeric') ))


# The data's summary: ranks as JSON gives them, and an object's own.
expect_identical(schema_data(list(ranks = list('Phylum', 'Genus')))$ranks, c('Phylum', 'Genus'))
rb <- structure(list(counts = t(mieco::ex_counts), taxonomy = matrix('p', 6, 1, dimnames = list(colnames(mieco::ex_counts), 'Phylum'))), class = 'rbiom')
expect_identical(mieco_data(rb)$ranks, 'Phylum')


# What is known of a value: a column, values (as JSON gives them), or an
# object.
expect_identical(samples_facts(list('a', 'b'), info)$levels, c('a', 'b'))
expect_identical(samples_facts('nope', info), list(name = 'nope'))
expect_identical(samples_facts(mean, info), list())
expect_null(samples_facts(NULL, info))
expect_true(rule_holds(list(param = 'groups', n_levels = 2), 7, info))


# The room for levels below a share of the samples.
room <- function (v, share = 0.5, i = info, value = NULL) levels_room(list(levels_below_samples = share), v, i, value)[c('levels', 'room')]
expect_identical(room('g'), list(levels = 3L, room = 5))
expect_identical(room('h'), list(levels = 1, room = 5))
expect_identical(room('x'), list(levels = 1, room = 5))
expect_null(levels_room(list(levels_below_samples = 'boot'), 'g', info))
expect_null(levels_room(list(levels_below_samples = 0.5), 'y', info))
expect_identical(room('g', i = info['columns'])$room, 5)       # 9 with a value, 1 without
expect_null(levels_room(list(levels_below_samples = 0.5), 'h', info['columns']))


# Labels.
expect_identical(msg_labels(list(a = 'A', b = list(label = 'B', choices = list(u = 'U'))))$b, list(label = 'B', choices = c(u = 'U')))
bad(msg_labels(list(a = list(label = 1))), '`labels` must be NULL or a list named by argument')
bad(msg_labels(list(a = list(choices = list('U')))), '`labels` must be NULL or a list named by argument')
bad(msg_labels(list(a = NA)), '`labels` must be NULL or a list named by argument')


# Conditions in words: after "when", as what is asked, and as what the
# data hold instead.
cond <- list(
  list(list(n_levels = 2),       '`g` has exactly 2 levels',              '`g` must have exactly 2 levels',            '"g" has 3 levels'),
  list(list(max_levels = 2),     '`g` is numeric or has at most 2 levels', '`g` must be numeric or have at most 2 levels', '"g" has 3 levels'),
  list(list(min_levels = 4),     '`g` has at least 4 levels',             '`g` must have at least 4 levels',           '"g" has 3 levels'),
  list(list(class = 'numeric'),  '`g` is numeric',                        '`g` must be numeric',                       '"g" is categorical'),
  list(list(min_per_level = 2),  '`g` has at least 2 samples in every level', '`g` must have at least 2 samples in every level', 'level "v" of "g" has 1 sample'),
  list(list(min_per_level = 4),  '`g` has at least 4 samples in every level', '`g` must have at least 4 samples in every level', 'level "v" of "g" has 1 sample'),
  list(list(complete = TRUE),    '`g` has no missing values',             '`g` must have no missing values',           '"g" has 1 missing value'),
  list(list(levels_below_samples = 0.3), '`g` has fewer levels than 0.3 of the samples', '`g` must have fewer levels than 0.3 of the samples', '"g" has 3 levels, and 10 samples is 3') )
for (z in cond) {
  c1 <- c(list(param = 'g'), z[[1]])
  expect_identical(rule_text(c1), z[[2]], info = z[[2]])
  expect_identical(rule_must(c1), z[[3]], info = z[[2]])
  expect_identical(cond_fact(c1, 'g', info), z[[4]], info = z[[2]])
}
fact <- function (c, v, ...) cond_fact(c(list(param = 'g'), c), v, info, ...)
expect_identical(rule_must(list(param = 'g', n_levels = 2), negate = TRUE), '`g` can\'t have exactly 2 levels')
expect_identical(rule_must(list(any = list(list(param = 'a', is = 1), list(param = 'b', not_null = TRUE)))), '`a` is 1 or `b` is given')
expect_identical(rule_must(list(any = list(list(param = 'a', is = 1))), negate = TRUE), 'Not `a` is 1')
expect_identical(share_text(1), 'the samples')
expect_null(fact(list(n_levels = 2), NULL))
expect_identical(fact(list(n_levels = 2), 'x'), '"x" has 1 distinct value')
expect_identical(cond_fact(list(n_levels = 2), 'x', list(columns = list(x = list(class = 'numeric', n_distinct = 4)))), '"x" has 4 distinct values')
expect_identical(fact(list(n_levels = 2), 'h'), '"h" has 1 level')
expect_null(fact(list(n_levels = 2), 'y'))
expect_identical(fact(list(n_levels = 2), c('a', 'b', 'c')), 'it has 3 levels')
expect_null(fact(list(class = 'numeric'), 'nope'))
expect_null(fact(list(min_per_level = 1), 'g'))
expect_identical(cond_fact(list(min_per_level = 4), 'g', list(columns = list(g = list(class = 'categorical', levels = c('a', 'b'), n = c(9, 3))))),
                 'level "b" of "g" has 3 samples')
expect_identical(fact(list(min_per_level = 2), c('a', 'a', 'b')), 'level "b" has 1 sample')
expect_identical(fact(list(complete = TRUE), 'x'), '"x" has 2 missing values')
expect_null(fact(list(levels_below_samples = 0.5), 'y'))
expect_identical(fact(list(levels_below_samples = 'boot'), 'g', value = function (nm) 0.5), '"g" has 3 levels, and `boot` (0.5) of 10 samples is 5')
expect_null(fact(list(is = 1), 'g'))
# A number's range, open or closed.
expect_identical(cond_pred(list(param = 'a', min = 0, exclusive_min = TRUE, max = 1, exclusive_max = TRUE)), 'greater than 0 and less than 1')
expect_identical(cond_pred(list(param = 'a', min = 0, max = 1)), 'at least 0 and at most 1')


# Needs of the table.
expect_identical(needs_unmet(list(min_samples = 5, min_features = 9), list(n_samples = 3, n_features = 4)),
                 c('Needs at least 5 samples; the data have 3.', 'Needs at least 9 features; the data have 4.'))


# A condition negated.
expect_identical(cond_negate(list(param = 'a', not = 'z')), list(param = 'a', is = 'z'))
expect_identical(cond_negate(list(param = 'a', is_null = TRUE)), list(param = 'a', not_null = TRUE))
expect_identical(cond_negate(list(any = list(list(param = 'a', is = TRUE), list(param = 'b', not_null = TRUE)))),
                 list(list(param = 'a', is = FALSE), list(param = 'b', is_null = TRUE)))
expect_null(cond_negate(list(any = list(list(param = 'a', min = 1)))))
expect_null(cond_negate(list(param = 'a', class = 'numeric')))

# A rule that forbids, as the conditions under which an argument may be
# given; not repeated.
ps  <- lapply(c('a', 'b', 'k'), function (nm) list(name = nm, type = 'number'))
rul <- function (when) list(list(when = when, forbids = 'k'))
k_when <- function (rules) rules_as_when(rules, ps)[[3]]$when
expect_identical(k_when(rul(list(list(param = 'a', is = 1)))), list(list(param = 'a', not = 1)))
one <- rul(list(list(any = list(list(param = 'a', is = 1)))))
expect_identical(k_when(one), list(list(param = 'a', not = 1)))
expect_identical(k_when(c(one, one)), list(list(param = 'a', not = 1)))
expect_identical(k_when(rul(list(list(param = 'a', is = 1), list(param = 'b', is = 2)))),
                 list(list(any = list(list(param = 'a', not = 1), list(param = 'b', not = 2)))))
expect_null(k_when(rul(list(list(any = list(list(param = 'zz', is = 1)))))))
# One that needs others' values when an argument is given: when it matters.
expect_identical(k_when(list(list(when = list(list(param = 'k', not_null = TRUE)), requires = list(list(param = 'a', is = 1))))), list(list(param = 'a', is = 1)))


# Rules as problems: the metadata's missing values; a rule about one of
# several arguments.
prob <- function (rules, args = list(), i = info)
  vapply(rule_problems(rules, function (nm) args[[nm]], function (nm) !is.null(args[[nm]]), function (nm) !is.null(args[[nm]]),
                       function (nm) FALSE, i), `[[`, '', 'message')
need <- list(list(requires = list(list(param = 'data', complete = TRUE))))
expect_identical(prob(need), 'The metadata must have no missing values: "g" has 1 missing value.')
expect_identical(prob(need, i = list(columns = info$columns['x'])), 'The metadata must have no missing values: "x" has 2 missing values.')
expect_identical(prob(list(list(when = list(list(any = list(list(param = 'a', is = 1), list(param = 'b', is = 1)))), forbids = 'k')),
                      list(b = 1, k = 2)), '`k` can\'t be given when `a` is 1 or `b` is 1.')

# An argument's state: "auto" isn't a value set; one only R gives is set
# when it is supplied.
st <- schema_state(list(a = 'auto'), list(a = list(auto = TRUE), t = list(r_only = TRUE)), supplies = 't')
expect_false(st$set('a'))
expect_true(st$set('t') && st$given('t'))
# A method's names for the wrapper's arguments.
rs <- resolve_state(list(x = 1), list(x = list()), list(), 'da_test', NULL)
expect_true(rs$given('x') && rs$set('x') && rs$offer('x') && !rs$r_only('x'))
rs <- resolve_state(list(groups = 'x'), list(groups = list()), list(), 'dist_test', list(id = 'mantel', design = 'groups'))
expect_identical(rs$value('y'), 'x')
expect_true(rs$given('y') && rs$set('y') && rs$offer('y') && !rs$r_only('y'))


# The whole: a refused method with an unknown argument; norms, which have no
# function; several metrics; a plot of a result with one of something; a
# formula where one variable is taken; labels.
r <- mieco_resolve('da_test', list(test = 'nope', zzz = 1))
expect_identical(vapply(r$problems, `[[`, '', 'arg'), 'test')
bad(mieco_check('dist_ord', list(method = 'nope', zzz = 1)), '`method` must be one of')
expect_true(mieco_resolve('normalize', list(norm = 'clr'))$ok)
expect_null(registry_row(list(choices = list(list(id = 'a'))), 'b'))
r <- mieco_resolve('dist_test', list(test = 'anosim', formula = '~ g'), info)
expect_true(any(grepl('takes one variable, as `groups`, not a `formula`', vapply(r$problems, `[[`, '', 'message'), fixed = TRUE)))
expect_identical(method_rules('normalize', list(fn = NA, id = 'clr')), list())

# A method that names the wrapper's arguments its own way; needs of the
# function itself; a default that is no choice ("auto"); an argument that a
# rule in force forbids; a result with one of what is to choose.
r <- mieco_resolve('dist_test', list(test = 'mantel', groups = 'x', permutations = 9), info)
expect_identical(r$method, 'mantel')
r <- mieco_resolve('philr', list(), list(tree = FALSE))
expect_true(any(grepl('Needs a phylogenetic tree', vapply(r$problems, `[[`, '', 'message'), fixed = TRUE)))
expect_identical(mieco_resolve('alpha_power', list(groups = 'g'), info)$fn, 'alpha_power')
ps <- list(a = list(name = 'a', type = 'number'), k = list(name = 'k', type = 'number'))
st <- schema_state(list(a = 1), ps)
rp <- resolve_params('pcoa', ps, list(), list(list(when = list(list(param = 'a', is = 1)), forbids = 'k')), NULL, st, list(), NULL)
expect_identical(rp$k$why, 'Can\'t be given when `a` is 1.')
ak <- alpha_kruskal(cbind(shannon = c(1, 2, 3, 4, 5, 7)), rep(c('a', 'b'), 3), cpus = 1L)
expect_identical(mieco_resolve('plot_box', list(), kind = ak)$params$metric$why, 'The result has one metric, "shannon": there is nothing to choose.')
