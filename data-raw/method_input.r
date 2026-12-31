# What values each registered method accepts: the `input` column of the
# method registries (tests/full/schema/method_info.r, plans/fn_schema.md Part B), observed
# rather than declared. Run by hand from the package root with mieco
# installed; writes data-raw/method_input.csv. tests/full/{build,validation}/test-method_info.r
# checks the same rules against the registries.
#
#   counts       Refuses values that aren't whole numbers, or the registry
#                says it models counts (int_only, zero_free_ok = FALSE).
#   proportions  The same result when each sample is multiplied by its own
#                factor: it reads only each sample's relative abundances.
#                Checked on a table without zeros (every count plus 1), so
#                that a log-ratio method's pseudocount doesn't hide it.
#   abundances   Neither: any non-negative values, read as they are.
#
# Methods of distances (dist_ord, dist_test) take `distances`, and tests of
# alpha diversity values (alpha_test) take `values`.

library(mieco)

run_method <- function (wrapper, row, x, meta, tree) {
  id <- row$id
  g  <- if (row$design == 'none') NULL else 'grp'
  tr <- if (isTRUE(row$tree)) list(tree = tree)
  suppressWarnings(switch(wrapper,
    alpha_div     = do.call(alpha_div, c(list(x, id), tr)),
    beta_div      = do.call(beta_div, c(list(x, id), tr)),
    normalize     = normalize(x, id),
    replace_zeros = replace_zeros(x, id),
    batch_correct = batch_correct(x, id, 'grp', data = meta),
    feature_assoc = feature_assoc(x, id),
    count_ord     = do.call(count_ord, c(list(x, id, g, meta), tr)),
    da_test       = da_test(x, id, 'grp', meta, seed = 1) ))
}

same <- function (a, b) {
  a <- suppressWarnings(as.numeric(unlist(lapply(if (is.list(a)) a else list(a), function (v) if (is.numeric(v)) unclass(v)))))
  b <- suppressWarnings(as.numeric(unlist(lapply(if (is.list(b)) b else list(b), function (v) if (is.numeric(v)) unclass(v)))))
  length(a) == length(b) && length(a) > 0 && isTRUE(all.equal(a, b, tolerance = 1e-6))
}

set.seed(1)
n <- 30; p <- 12
x <- matrix(rpois(n * p, rep(exp(seq(1, 4, length.out = p)), each = n)), n, p,
            dimnames = list(paste0('S', seq_len(n)), paste0('F', seq_len(p))))
x[, 1] <- x[, 1] + 1L
meta <- data.frame(row.names = rownames(x), grp = rep(c('a', 'b'), n / 2))
nodes <- paste0(colnames(x), ':', round(runif(p, 0.1, 1), 3))
while (length(nodes) > 1L) {
  i <- sample(length(nodes), 2L)
  nodes <- c(nodes[-i], paste0('(', nodes[i[1]], ',', nodes[i[2]], '):', round(runif(1, 0.1, 1), 3)))
}
tree <- read_tree(paste0(sub(':[0-9.]+$', '', nodes), ';'))
k    <- sample(2:5, n, replace = TRUE)   # each sample's factor

out <- list()
for (w in c('alpha_div', 'beta_div', 'normalize', 'replace_zeros', 'batch_correct',
            'feature_assoc', 'count_ord', 'da_test')) {
  rows <- list_methods(w)
  for (i in seq_len(nrow(rows))) {
    row  <- rows[i, ]
    base <- tryCatch(run_method(w, row, x, meta, tree), error = function (e) e)
    frac <- tryCatch(run_method(w, row, x + 0.5, meta, tree), error = function (e) e)
    pos  <- tryCatch(run_method(w, row, x + 1L, meta, tree), error = function (e) e)
    scl  <- tryCatch(run_method(w, row, (x + 1L) * k, meta, tree), error = function (e) e)
    ok   <- !inherits(base, 'error')
    declared_counts <- isTRUE(row$int_only) || identical(row$zero_free_ok, FALSE)
    input <- if (!ok) NA_character_
      else if (inherits(frac, 'error') || declared_counts) 'counts'
      else if (!inherits(scl, 'error') && !inherits(pos, 'error') && same(pos, scl)) 'proportions'
      else 'abundances'
    out[[length(out) + 1L]] <- data.frame(
      wrapper = w, id = row$id, runs = ok,
      refuses_fractions = inherits(frac, 'error'),
      declared_counts = declared_counts,
      scale_invariant = ok && !inherits(scl, 'error') && !inherits(pos, 'error') && same(pos, scl),
      input = input,
      error = if (ok) '' else conditionMessage(base) )
  }
}
out <- do.call(rbind, out)
for (w in c('dist_ord', 'dist_test'))
  out <- rbind(out, data.frame(wrapper = w, id = list_methods(w)$id, runs = TRUE, refuses_fractions = NA,
                               declared_counts = NA, scale_invariant = NA, input = 'distances', error = ''))
out <- rbind(out, data.frame(wrapper = 'alpha_test', id = list_methods('alpha_test')$id, runs = TRUE,
                             refuses_fractions = NA, declared_counts = NA, scale_invariant = NA,
                             input = 'values', error = ''))
utils::write.csv(out, 'data-raw/method_input.csv', row.names = FALSE)
print(table(out$wrapper, out$input, useNA = 'ifany'))
print(out[!out$runs, c('wrapper', 'id', 'error')])
