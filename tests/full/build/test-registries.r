# (Build tier.) list_metrics(), list_norms(), list_methods() and the other listers are the
# core's (src/core/call_registry.c), from the rows of its schema: here against the
# registries themselves (METRICS, DA_TESTS, ... in R/) and what is said of their methods
# (tests/full/schema/registries.r). One that differs is a stale src/core/schema_data.c:
# run data-raw/schema_json.r.
use_schema_source('methods_of', 'norms_of')

LISTERS <- stats::setNames(WRAPPERS$lister, WRAPPERS$wrapper)
own     <- function (df) df[setdiff(names(df), c(METHOD_INFO_COLS, 'seed', 'tree', 'added'))]
for (w in setdiff(WRAPPERS$wrapper, 'normalize')) {
  df <- methods_of(w)
  expect_identical(list_methods(w), df, info = w)
  if (w %in% c('alpha_div', 'beta_div')) next
  f  <- get(LISTERS[[w]])
  expect_identical(f(), df, info = w)
  expect_identical(f(nm = 'name'), `rownames<-`(df, df$name), info = w)
  expect_identical(f('id'), df$id, info = w)
  expect_identical(f('name', nm = 'id'), stats::setNames(df$name, df$id), info = w)
  # A method's list is what its matcher gives, and `func` the function itself.
  one <- f('list')
  expect_identical(names(one), df$id, info = w)
  expect_identical(one, lapply(stats::setNames(nm = df$id), get(WRAPPERS$matcher[WRAPPERS$wrapper == w])), info = w)
  expect_identical(f('func'), stats::setNames(lapply(one, `[[`, 'func'), df$id), info = w)
  expect_identical(names(f('list', nm = NA_character_)), NULL, info = w)
}

n <- norms_of()
rownames(n) <- NULL
expect_identical(list_norms(), n)
expect_identical(list_norms('list', kind = 'presence'), list(binary = as.list(n[n$id == 'binary', 1:6])))
z <- list_methods('normalize')
expect_identical(names(z), c('id', 'name', 'design', setdiff(names(n), c('id', 'name')), 'seed', 'tree', 'added'))
expect_identical(z$id, setdiff(NORMS$id, 'none'))
expect_identical(as.list(z[names(n)]), as.list(n[n$id != 'none', ]))
expect_identical(z$added, method_added(z$id))

# In the order of METRICS, the name first.
m    <- rbind(methods_of('alpha_div'), methods_of('beta_div'))
m    <- m[match(METRICS$id, m$id), c('name', 'id', setdiff(names(m), c('name', 'id', 'design', 'seed', 'tree', 'added')))]
rownames(m) <- NULL
expect_identical(as.list(list_metrics()), as.list(m))
expect_identical(list_metrics('beta', 'id', phylo = TRUE), METRICS$id[METRICS$div == 'beta' & METRICS$phylo])
expect_identical(rownames(list_metrics('alpha', nm = 'id')), METRICS$id[METRICS$div == 'alpha'])
f <- list_metrics(val = 'list')$faith
expect_identical(f[c('id', 'phylo', 'func', 'params')], list(id = 'faith', phylo = TRUE, func = faith, params = names(formals(faith))))
# A metric's list is what match_metric() gives: TRUE and FALSE, not their text.
one <- list_metrics(val = 'list')
for (id in names(one)) expect_identical(one[[id]][names(match_metric(id, div = one[[id]]$div))], match_metric(id, div = one[[id]]$div), info = id)
expect_identical(lapply(one, `[[`, 'weighted'), as.list(stats::setNames(METRICS$weighted, METRICS$id)))
expect_identical(nrow(list_metrics('alpha', true_metric = TRUE)), 0L)

expect_identical(list_wrappers(), WRAPPERS)
expect_identical(list_gradients(), GRADIENTS)
expect_identical(list_gradients('diverging')$id, GRADIENTS$id[GRADIENTS$kind == 'diverging'])

# Mistakes.
expect_error(list_metrics('gamma'), "`div` must be 'alpha', 'beta' or NA.", fixed = TRUE, class = 'mieco_input_error')
expect_error(list_metrics(phylo = 'yes'), 'Invalid value for `phylo`: yes', fixed = TRUE, class = 'mieco_input_error')
expect_error(list_metrics(phylo = c(TRUE, FALSE)), '`phylo` must be TRUE, FALSE or NULL.', fixed = TRUE, class = 'mieco_input_error')
expect_error(list_da_tests('ids'), "`val` must be one of 'data.frame', 'list'", fixed = TRUE, class = 'mieco_input_error')
expect_error(list_da_tests(nm = 'ids'), "`nm` must be 'id', 'name' or NA.", fixed = TRUE, class = 'mieco_input_error')
expect_error(list_dist_tests(groups = c('numeric', 'x')), 'Invalid value for `groups`: x', fixed = TRUE, class = 'mieco_input_error')
expect_error(list_norms(kind = 'x'), '`kind` must be NULL or one of "none", "scaling"', fixed = TRUE, class = 'mieco_input_error')
expect_error(list_methods('pcoa'), '`wrapper` must be one of "alpha_div", "beta_div"', fixed = TRUE, class = 'mieco_input_error')
