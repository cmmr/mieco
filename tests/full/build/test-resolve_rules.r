# The parts of mieco_resolve() (src/core/schema_*.c), by conditions, specs and entries
# that are made up: what is known of a value, whether a condition holds, a rule in
# words, what the data hold instead, needs, negated conditions, and rules as problems.

use_schema_source('cond_negate', 'rules_as_when')
bad   <- function (expr, msg) expect_error(expr, msg, fixed = TRUE, class = 'mieco_input_error')
info  <- list(
  n_samples = 10,
  columns = list(
    g = list(class = 'categorical', levels = c('u', 'v', 'w'), n = c(5, 1, 3), n_missing = 1),
    h = list(class = 'categorical', levels = 'one'),
    x = list(class = 'numeric', n_distinct = 1, n_missing = 2),
    y = list(class = 'numeric') ))
# A condition on `g`, for its value `v` and those of others in `...`.
on    <- function (c, v = NULL, data = info, ...) core_condition(c(list(param = 'g'), c), c(if (!is.null(v)) list(g = v), list(...)), data)


# The data's summary: ranks as JSON gives them, and an object's own.
rank <- function (data) core_value(list(type = 'rank'), 'genus', data)
expect_identical(rank(list(ranks = list('Phylum', 'Genus'))), 'genus')
bad(rank(list(ranks = list('Phylum', 'Class'))), 'must be one of the ranks: Phylum, Class.')
rb <- structure(list(counts = t(mieco::ex_counts), taxonomy = matrix('p', 6, 1, dimnames = list(colnames(mieco::ex_counts), 'Phylum'))), class = 'rbiom')
expect_identical(mieco_data(rb)$ranks, 'Phylum')


# What is known of a value: a column, values (as JSON gives them), or an
# object.
expect_identical(on(list(n_levels = 3), list('a', 'b'))$fact, 'it has 2 levels')
expect_identical(on(list(class = 'numeric'), 'nope')[c('holds', 'fact')], list(holds = TRUE, fact = NULL))
expect_identical(on(list(class = 'numeric'), mean)[c('holds', 'fact')], list(holds = TRUE, fact = NULL))
expect_null(on(list(class = 'numeric'))$fact)
expect_true(on(list(n_levels = 2), 7)$holds)


# The room for levels below a share of the samples.
room <- function (v, share = 0.5, i = info, ...) on(list(levels_below_samples = share), v, i, ...)$fact
expect_identical(room('g'), '"g" has 3 levels, and 10 samples is 5')
expect_identical(room('h'), '"h" has 1 levels, and 10 samples is 5')
expect_identical(room('x'), '"x" has 1 levels, and 10 samples is 5')
expect_null(room('g', 'boot'))
expect_null(room('y'))
expect_identical(room('g', i = info['columns']), '"g" has 3 levels, and 10 samples is 5')       # 9 with a value, 1 without
expect_null(room('h', i = info['columns']))


# Labels.
lab <- list(g = 'Grouping', b = list(label = 'B', choices = list(u = 'U')))
expect_identical(core_condition(list(param = 'b', is = c('u', 'v')), labels = lab)$text, 'B is U or "v"')
expect_identical(core_condition(list(param = 'g', is = 'u'), labels = lab)$text, 'Grouping is "u"')
labels <- function (x) core_condition(list(param = 'a', is = 1), labels = x)
for (x in list(list(a = list(label = 1)), list(a = list(choices = list('U'))), list(a = NA), list('A'), 5, list(a = list(name = 'A'))))
  bad(labels(x), '`labels` must be NULL or a list named by argument')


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
  expect_identical(on(z[[1]], 'g')[c('text', 'must', 'fact')], list(text = z[[2]], must = z[[3]], fact = z[[4]]), info = z[[2]])
}
fact <- function (c, v, ...) on(c, v, ...)$fact
says <- function (cond) core_condition(cond)[c('text', 'must', 'must_not')]
expect_identical(on(list(n_levels = 2))$must_not, "`g` can't have exactly 2 levels")
expect_identical(says(list(any = list(list(param = 'a', is = 1), list(param = 'b', not_null = TRUE))))$must, '`a` is 1 or `b` is given')
expect_identical(says(list(any = list(list(param = 'a', is = 1))))$must_not, 'Not `a` is 1')
expect_identical(on(list(levels_below_samples = 1))$text, '`g` has fewer levels than the samples')
expect_null(fact(list(n_levels = 2), NULL))
expect_identical(fact(list(n_levels = 2), 'x'), '"x" has 1 distinct value')
expect_identical(fact(list(n_levels = 2), 'x', list(columns = list(x = list(class = 'numeric', n_distinct = 4)))), '"x" has 4 distinct values')
expect_identical(fact(list(n_levels = 2), 'h'), '"h" has 1 level')
expect_null(fact(list(n_levels = 2), 'y'))
expect_identical(fact(list(n_levels = 2), c('a', 'b', 'c')), 'it has 3 levels')
expect_null(fact(list(class = 'numeric'), 'nope'))
expect_null(fact(list(min_per_level = 1), 'g'))
expect_identical(fact(list(min_per_level = 4), 'g', list(columns = list(g = list(class = 'categorical', levels = c('a', 'b'), n = c(9, 3))))),
                 'level "b" of "g" has 3 samples')
expect_identical(fact(list(min_per_level = 2), c('a', 'a', 'b')), 'level "b" has 1 sample')
expect_identical(fact(list(complete = TRUE), 'x'), '"x" has 2 missing values')
expect_null(fact(list(levels_below_samples = 0.5), 'y'))
expect_identical(fact(list(levels_below_samples = 'boot'), 'g', boot = 0.5), '"g" has 3 levels, and `boot` (0.5) of 10 samples is 5')
expect_null(fact(list(is = 1), 'g'))
# A number's range, open or closed.
expect_identical(says(list(param = 'a', min = 0, exclusive_min = TRUE, max = 1, exclusive_max = TRUE))$text, '`a` is greater than 0 and less than 1')
expect_identical(says(list(param = 'a', min = 0, max = 1))$text, '`a` is at least 0 and at most 1')


# Needs of the table.
msgs <- function (r) vapply(r$problems, `[[`, '', 'message')
expect_identical(msgs(core_entry(list(a = list()), data = list(n_samples = 3, n_features = 4), needs = list(min_samples = 5, min_features = 9))),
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
  msgs(core_entry(list(a = list(type = 'number'), b = list(type = 'number'), k = list(type = 'number')), rules, args, i))
need <- list(list(requires = list(list(param = 'data', complete = TRUE))))
expect_identical(prob(need), 'The metadata must have no missing values: "g" has 1 missing value.')
expect_identical(prob(need, i = list(columns = info$columns['x'])), 'The metadata must have no missing values: "x" has 2 missing values.')
expect_identical(prob(list(list(when = list(list(any = list(list(param = 'a', is = 1), list(param = 'b', is = 1)))), forbids = 'k')),
                      list(b = 1, k = 2)), '`k` can\'t be given when `a` is 1 or `b` is 1.')

# An argument's state: "auto" isn't a value set; one only R gives is set
# when it is supplied.
own <- list(a = list(type = 'number', auto = 'Chosen.', default = 'auto'), t = list(type = 'tree', r_only = TRUE))
of  <- function (rule, args = list(), supplies = NULL) length(core_entry(own, list(rule), args, supplies = supplies)$problems)
expect_identical(of(list(requires = 'a'), list(a = 'auto')), 1L)
expect_identical(of(list(requires = 'a'), list(a = 1)), 0L)
expect_identical(of(list(requires = 't')), 0L)                          # (Not known: left to the function.)
expect_identical(of(list(requires = 't'), supplies = 't'), 0L)
expect_identical(of(list(forbids = 't'), supplies = 't'), 1L)
expect_identical(of(list(any_of = c('a', 't')), supplies = character(0)), 1L)


# The whole: a refused method with an unknown argument; norms, which have no
# function; several metrics; a plot of a result with one of something; a
# formula where one variable is taken; labels.
r <- mieco_resolve('da_test', list(test = 'nope', zzz = 1))
expect_identical(vapply(r$problems, `[[`, '', 'arg'), 'test')
bad(mieco_check('dist_ord', list(method = 'nope', zzz = 1)), '`method` must be one of')
expect_true(mieco_resolve('normalize', list(norm = 'clr'))$ok)
r <- mieco_resolve('dist_test', list(test = 'anosim', formula = '~ g'), info)
expect_true(any(grepl('takes one variable, as `groups`, not a `formula`', vapply(r$problems, `[[`, '', 'message'), fixed = TRUE)))

# A method that names the wrapper's arguments its own way; needs of the
# function itself; a default that is no choice ("auto"); an argument that a
# rule in force forbids; a result with one of what is to choose.
r <- mieco_resolve('dist_test', list(test = 'mantel', groups = 'x', permutations = 9), info)
expect_identical(r$method, 'mantel')
r <- mieco_resolve('philr', list(), list(tree = FALSE))
expect_true(any(grepl('Needs a phylogenetic tree', vapply(r$problems, `[[`, '', 'message'), fixed = TRUE)))
expect_identical(mieco_resolve('alpha_power', list(groups = 'g'), info)$fn, 'alpha_power')
ps <- list(a = list(type = 'number'), k = list(type = 'number'))
expect_identical(core_entry(ps, list(list(when = list(list(param = 'a', is = 1)), forbids = 'k')), list(a = 1))$params$k$why, 'Can\'t be given when `a` is 1.')
ak <- alpha_kruskal(cbind(shannon = c(1, 2, 3, 4, 5, 7)), rep(c('a', 'b'), 3), cpus = 1L)
expect_identical(mieco_resolve('plot_box', list(), kind = ak)$params$metric$why, 'The result has one metric, "shannon": there is nothing to choose.')


# Conditions on an argument of several values (`some`, `none`), and between
# two numbers (`above`), in words and turned round.
sm <- list(param = 'k', some = c('u', 'v'))
no <- list(param = 'k', none = c('u', 'v'))
ab <- list(param = 'a', above = 'b')
expect_identical(core_condition(sm)$text, '`k` has "u" or "v"')
expect_identical(core_condition(no)$text, '`k` has none of "u" or "v"')
expect_identical(core_condition(ab)$text, '`a` is more than `b`')
expect_identical(core_condition(sm)$must, '`k` has "u" or "v"')
expect_identical(core_condition(ab)$must, '`a` must be more than `b`')
expect_identical(cond_negate(sm), no)
expect_identical(cond_negate(no), sm)
expect_null(cond_negate(ab))
holds <- function (cond, ...) core_condition(cond, list(...))$holds
expect_true(holds(sm, k = c('w', 'v')) && !holds(sm, k = 'w') && holds(no))
# From R, `patterns` can hold matrices.
expect_true(holds(sm, k = list(diag(2), 'u')) && holds(no, k = diag(2)))
expect_true(holds(ab, a = 3, b = 2) && !holds(ab, a = 2, b = 2) && holds(ab, a = 3))
expect_identical(prob(list(list(requires = list(ab))), list(a = 1, b = 1)), '`a` must be more than `b`.')

# largevis(): `n_neighbors` counts the sample itself, so must be more than
# `perplexity`; refused at `n_neighbors`, as the function does.
says <- function (r) paste(vapply(r$problems, function (p) paste0(p$arg, ': ', p$message), ''), collapse = ' / ')
expect_identical(says(mieco_resolve('largevis', list(perplexity = 15, n_neighbors = 15))),
                 'n_neighbors: `n_neighbors` must be more than `perplexity`.')
expect_identical(says(mieco_resolve('dist_ord', list(method = 'largevis', perplexity = 15, n_neighbors = 10),
                                    labels = list(n_neighbors = 'Neighbors', perplexity = 'Perplexity'))),
                 'n_neighbors: Neighbors must be more than Perplexity.')
expect_true(mieco_resolve('largevis', list(perplexity = 15, n_neighbors = 16))$ok)
expect_true(mieco_resolve('largevis', list(n_neighbors = 5))$ok)   # with "auto"
expect_true(mieco_resolve('largevis', list(perplexity = 80))$ok)
bad(largevis(dist(1:20), perplexity = 15, n_neighbors = 15), '`n_neighbors` must be more than')

# alpha_clme(): `nodes` are levels of the ordered variable, and only of the
# patterns that have one.
dose <- factor(rep(c('none', 'low', 'high'), each = 4), levels = c('none', 'low', 'high'))
md   <- data.frame(dose = dose, two = factor(rep(1:2, 6)), day = rep(c(0, 3, 7), 4), age = 1:12)
sch  <- stats::setNames(mieco_schema('alpha_clme')$params, vapply(mieco_schema('alpha_clme')$params, `[[`, '', 'name'))$nodes
expect_identical(sch$type, 'levels')
expect_identical(sch$of, 'groups')
expect_identical(sch$when, list(list(param = 'patterns', some = c('umbrella', 'valley', 'tree', 'tree_decreasing'))))
clme <- function (...) mieco_resolve('alpha_clme', list(...), md)
expect_false(clme(groups = 'dose')$params$nodes$active)
expect_true(clme(groups = 'dose', patterns = c('increasing', 'tree'))$params$nodes$active)
expect_identical(says(clme(groups = 'dose', nodes = 'low')),
                 'nodes: `nodes` can\'t be given when `patterns` has none of "umbrella", "valley", "tree" or "tree_decreasing".')
expect_identical(says(clme(groups = 'dose', patterns = 'tree', nodes = c('low', 'huge'))),
                 'nodes: `nodes` must be values of `groups` ("dose": none, low, high) or their numbers, not huge.')
expect_true(clme(groups = 'dose', patterns = 'tree', nodes = 'low')$ok)
# By number; and of a numeric column, whose values it may name.
expect_true(clme(groups = 'dose', patterns = 'tree', nodes = 3)$ok)
expect_identical(vapply(clme(groups = 'dose', patterns = 'tree', nodes = 4)$problems, `[[`, '', 'arg'), 'nodes')
expect_identical(vapply(clme(groups = 'day', patterns = 'tree', nodes = 9)$problems, `[[`, '', 'arg'), 'nodes')
expect_true(clme(groups = 'day', patterns = 'tree', nodes = 2)$ok)
expect_true(clme(groups = 'day', patterns = 'tree', nodes = '3')$ok)
# Of `term`, or the formula's first term, as `groups` stands for them.
expect_true(grepl('values of `term` ("dose"', says(clme(formula = '~ age + dose', term = 'dose', patterns = 'tree', nodes = 'x')), fixed = TRUE))
expect_true(grepl('values of `formula` ("dose"', says(clme(formula = '~ dose + age', patterns = 'tree', nodes = 'x')), fixed = TRUE))
expect_true(grepl('values of `formula` ("dose"', says(clme(formula = list(terms = c('dose', 'age')), patterns = 'tree', nodes = 'x')), fixed = TRUE))
for (f in c('~ log(age)', '~ 1')) expect_true(clme(formula = f, patterns = 'tree', nodes = 'x')$ok)
expect_true(clme(formula = '~ log(age) + dose', patterns = 'tree', nodes = 'x')$ok)
# Through alpha_test().
expect_identical(vapply(mieco_resolve('alpha_test', list(test = 'alpha_clme', groups = 'dose', patterns = 'tree', nodes = 'x'), md)$problems, `[[`, '', 'arg'), 'nodes')
# An unknown peak needs a level between the first and the last.
expect_identical(says(clme(groups = 'two', patterns = c('increasing', 'umbrella'))),
                 'groups: `groups` must have at least 3 levels when `patterns` has "umbrella" or "valley" and `nodes` is not given: "two" has 2 levels.')
expect_true(clme(groups = 'two', patterns = 'umbrella', nodes = '1')$ok)


# The columns that don't change within another's values.
d <- data.frame(id = c(1, 1, 2, 2, NA), trt = c('a', 'a', 'b', NA, 'b'), day = c(0, 1, 0, 1, 0), w = c(0.5, 0.5, 1, 1, 1), key = letters[1:5])
expect_identical(lapply(mieco_data(data = d)$columns, `[[`, 'constant'),
                 list(id = c('trt', 'w'), trt = c('id', 'w'), day = character(0), w = NULL, key = NULL))
cw  <- list(param = 'groups', constant_within = 'plots')
i2  <- mieco_data(data = d)
chg <- function (v, by = 'id', i = i2, c = cw) sub('" changes within .*', '', sub('^"', '', core_condition(c, stats::setNames(list(v, by), c(c$param, 'plots')), i)$fact))
none <- function (...) length(chg(...)) == 0L
expect_identical(chg(c('day', 'trt')), 'day')
expect_identical(chg(list('day'), i = d), 'day')
expect_true(none(c(1, 2)))
expect_true(none('day', 'nope'))
expect_identical(chg('day', 'key'), character(0))
expect_true(none('nope') && none('id'))
fw  <- list(param = 'formula', constant_within = 'plots')
expect_true(none('~ .', c = fw) && none('~ trt', c = fw) && none('~ trt:day', c = fw))
expect_identical(chg('~ trt + log(day)', c = fw), 'day')
expect_identical(core_condition(cw)$text, '`groups` is the same in all the samples of each of `plots`')
expect_identical(core_condition(fw)$must, '`formula` must test what is the same in all the samples of each of `plots`')
expect_true(none('trt', i = list(columns = list(id = list(class = 'categorical', constant = list('trt')), trt = list(class = 'categorical')))))


# What a split will give, before the run: the levels without a result, as a
# note, with the reasons that the result gives; a problem when none can. ====
sd <- data.frame(
  site = c(rep('gut', 8), rep('oral', 7), rep('ear', 2), 'nose'), arm = c(rep(c('a', 'b'), 4), rep('a', 7), 'a', 'b', 'a'),
  age = c(1:17, NA), twin = rep(1:9, each = 2), id = sprintf('s%02d', 1:18), rooms = c(rep('u', 8), rep('v', 10)), stringsAsFactors = FALSE )
set.seed(9)
sx  <- stats::setNames(stats::rnorm(18), rownames(sd))
out <- function (...) mieco_resolve(...)[c('ok', 'problems', 'notes')]
r   <- out('alpha_test', list(test = 'alpha_lm', groups = 'arm', split = 'site'), sd)
expect_true(r$ok)
expect_identical(r$notes[[1]]$message, '3 of the 4 levels of "site" will have no result: "ear", "nose", "oral".')
ran <- suppressWarnings(alpha_lm(sx, 'arm', sd, split = 'site'))
lv  <- as.data.frame(ran, part = 'levels')
expect_identical(names(r$notes[[1]]$levels), as.character(lv$site[!lv$tested]))
expect_identical(r$notes[[1]]$levels, list(
  ear = 'It has 2 samples, and at least 3 are needed.', nose = 'It has one sample, and at least 3 are needed.',
  oral = "'arm' is 'a' in all of its samples, so there is nothing to compare." ))
expect_identical(r$notes[[1]]$levels$oral, lv$reason[lv$site == 'oral'])
# From the summary, which doesn't say which level has which groups.
r <- out('alpha_test', list(test = 'alpha_lm', groups = 'arm', split = 'site'), mieco_data(data = sd))
expect_identical(names(r$notes[[1]]$levels), c('ear', 'nose'))
expect_identical(out('alpha_lm', list(groups = 'arm', split = 'rooms'), sd)$notes, list(list(
  arg = 'split', message = '1 of the 2 levels of "rooms" will have no result: "v".',
  levels = list(v = "'arm' is 'a' in all of its samples, so there is nothing to compare.") ))[0L])   # one sample there is b
# None can have one: too few samples, one group in each, or both.
none <- function (fn, args, data = sd) {
  r <- mieco_resolve(fn, args, data)
  expect_false(r$ok)
  expect_identical(r$notes, list())
  expect_identical(vapply(r$problems, function (p) paste(p$arg, p$type), ''), 'split data')
  expect_error(mieco_check(fn, args, data), r$problems[[1]]$message, fixed = TRUE, class = 'mieco_input_error')
  r$problems[[1]]$message
}
expect_identical(none('alpha_lm', list(groups = 'arm', split = 'twin')),
                 '`split` leaves too few samples in every level: at least 3 are needed, and the largest level of "twin", "1", has 2.')
expect_error(suppressWarnings(alpha_lm(sx, 'arm', sd, split = 'twin')), class = 'mieco_input_error')
expect_identical(none('alpha_kruskal', list(groups = 'rooms', split = 'site'), sd[-18, ]), '`split` leaves nothing to compare: "rooms" has one value in each level of "site".')
expect_identical(none('alpha_kruskal', list(groups = 'rooms', split = 'site'), mieco_data(data = sd[-18, ])), '`split` leaves nothing to compare: "rooms" has one value in each level of "site".')
expect_error(suppressWarnings(alpha_kruskal(sx, 'rooms', sd, split = 'site')), class = 'mieco_input_error')
expect_identical(none('alpha_lm', list(groups = 'arm', split = 'site'), sd[9:18, ]),
                 '`split` leaves no level of "site" that can be analysed: 2 of 3 have fewer than 3 samples, and "arm" has one value in each of the others.')
expect_identical(none('pcoa', list(split = 'id')), '`split` must have at least two samples in each level, on average: "id" has 18 different values among 18 samples.')
expect_identical(none('pcoa', list(split = 'age'), mieco_data(data = sd)), '`split` must have at least two samples in each level, on average: "age" has 17 different values among 18 samples.')
expect_error(pcoa(dist(sx), data = sd, split = 'id'), '`split` has 18 different values among 18 samples')
# What needs no groups, or no more than a sample; labels; no split, or one
# that is refused, or a column not known; values.
expect_identical(out('alpha_kruskal', list(groups = 'arm'), sd)$notes, list())
expect_identical(out('core_features', list(groups = 'rooms', split = 'site'), sd), list(ok = TRUE, problems = list(), notes = list()))
expect_identical(names(out('stochasticity_ratio', list(groups = 'rooms', split = 'site'), sd)$notes[[1]]$levels), 'nose')
expect_identical(out('pcoa', list(split = 'site'))$notes, list())
expect_identical(out('pcoa', list(split = 'twin'), mieco_data(data = sd))$notes, list())
expect_identical(out('alpha_kruskal', list(groups = 'arm', split = 'arm'), sd)$problems[[1]]$type, 'invalid')
expect_identical(names(out('pcoa', list(split = c(rep('u', 9), rep('v', 8), 'w')), sd)$notes[[1]]$levels), 'w')
expect_true(grepl('^Split by leaves too few', mieco_resolve('alpha_lm', list(groups = 'arm', split = 'twin'), sd, labels = list(split = 'Split by'))$problems[[1]]$message))
s9 <- data.frame(cage = c(rep('big', 7), letters[1:7]), stringsAsFactors = FALSE)
expect_identical(out('pcoa', list(split = 'cage'), s9[c(1:7, 8:14, 1:7), , drop = FALSE])$notes[[1]]$message,
                 '7 of the 8 levels of "cage" will have no result: "a", "b", "c", "d", "e", and 2 more.')
# Samples without a value of the call's other variables don't count.
s7 <- transform(sd, age = c(1, 2, 3, NA, NA, NA, NA, NA, 9:18), arm = rep(c('a', 'b'), 9))
expect_identical(out('alpha_lm', list(groups = 'arm', formula = '~ arm + age', term = 'arm', split = 'rooms'), s7)$notes, list())
s7$age[3] <- NA
expect_identical(out('alpha_lm', list(formula = '~ arm + age', term = 'arm', split = 'rooms'), s7)$notes[[1]]$levels, list(u = 'It has 2 samples, and at least 3 are needed.'))
s7$age[1:2] <- NA
expect_identical(out('alpha_lm', list(formula = '~ arm + age', term = 'arm', split = 'rooms'), s7)$notes[[1]]$levels, list(u = 'It has no samples, and at least 3 are needed.'))

