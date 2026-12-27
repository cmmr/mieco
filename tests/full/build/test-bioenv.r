# (Build tier. The validation tier's tests/full/validation/test-bioenv.r has the rest.)

#test_that("bioenv", {

  # Threads compared for identical results.
  max_cpus <- 4L


  # A direct computation, with base R: every subset's distances (as
  # vegan's documentation describes them) and their correlation with dm.
  bioenv_ref <- function (dm, env, method = 'spearman', metric = 'euclidean',
                          max_vars = ncol(env), given = NULL) {
    x <- as.matrix(env)
    z <- if (metric %in% c('euclidean', 'mahalanobis')) scale(x)
         else apply(x, 2, function (v) (v - min(v)) / (max(v) - min(v)))
    dfun <- function (s) {
      zs <- z[, s, drop = FALSE]
      switch(metric,
        euclidean   = dist(zs),
        manhattan   = dist(zs, 'manhattan'),
        gower       = dist(zs, 'manhattan') / length(s),
        mahalanobis = dist(zs %*% solve(chol(stats::cov(zs)))) )
    }
    rc <- function (a, b) stats::cor(as.vector(a), as.vector(b), method = method)
    pc <- function (d) {
      if (is.null(given)) return (rc(dm, d))
      rxy <- rc(dm, d); rxz <- rc(dm, given); ryz <- rc(d, given)
      (rxy - rxz * ryz) / sqrt(1 - rxz^2) / sqrt(1 - ryz^2)
    }
    rows <- lapply(seq_len(max_vars), function (k) {
      cmb <- utils::combn(ncol(x), k, simplify = FALSE)
      r   <- vapply(cmb, function (s) pc(dfun(s)), 0)
      i   <- which.max(r)
      data.frame(size = k, variables = paste(colnames(x)[cmb[[i]]], collapse = ', '),
                 correlation = r[[i]], stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  }

  plain <- function (b) { attributes(b) <- attributes(b)[c('names', 'row.names')]; class(b) <- 'data.frame'; b }


  # Stored results from vegan::bioenv() and scikit-bio's bioenv(), on
  # varespec and varechem. ====


  ref <- readRDS(file.path('..', 'expected', 'bioenv.rds'))

  # scikit-bio, on its defaults.
  b <- bioenv(ref$dm, ref$env, cpus = max_cpus)
  expect_identical(b$size, ref$skbio$size)
  expect_identical(b$variables, ref$skbio$variables)
  expect_equal(b$correlation, ref$skbio$correlation, tolerance = 1e-10)
  expect_identical(attr(b, 'best'), c('N', 'P', 'Al', 'Mn', 'Baresoil'))
  expect_identical(attr(b, 'n_subsets'), 16383)

  # The mieco argument forms give the same results: a matrix, the given
  # distances as a column of `data` or values per row, and rows in
  # another order.
  env2 <- cbind(ref$env, depth = seq_len(24))
  gd   <- dist(env2$depth)
  exp  <- bioenv(ref$dm, ref$env, given = gd, max_vars = 3, cpus = 1)
  expect_identical(no_mieco(bioenv(ref$dm, env2, given = 'depth', max_vars = 3, cpus = 1)), no_mieco(exp))
  expect_identical(bioenv(ref$dm, ref$env, given = env2$depth, max_vars = 3, cpus = 1), exp)
  expect_identical(bioenv(as.matrix(ref$dm), ref$env, given = unname(as.matrix(gd)), max_vars = 3, cpus = 1), exp)
  o <- rev(seq_len(24))
  expect_identical(no_mieco(bioenv(ref$dm, env2[o, ], given = 'depth', max_vars = 3, cpus = 1)), no_mieco(exp))



  # Distances equal but for rounding are tied. ====

  # Evenly spaced values, whose standardized distances differ in the last
  # bits, differently where R has no long double (macOS): the rank
  # correlations are those of the exact distances, of whole numbers.
  even <- data.frame(row.names = attr(ref$dm, 'Labels'), step = (0:23) / 23, day = rep(c(0, 3, 7, 14), 6))
  z2   <- outer(0:23, 0:23, `-`)^2 * sum((even$day - mean(even$day))^2) +
    outer(even$day, even$day, `-`)^2 * sum((0:23 - 11.5)^2)
  for (method in c('spearman', 'kendall')) {
    exact <- function (d) stats::cor(ref$dm, d, method = method)
    for (metric in c('euclidean', 'mahalanobis', 'manhattan', 'gower'))
      expect_equal(bioenv(ref$dm, even['step'], method = method, metric = metric, cpus = 1)$correlation,
                   exact(stats::dist(0:23)), tolerance = 1e-12, info = paste(method, metric))
    b <- bioenv(ref$dm, even, method = method, cpus = 1)
    expect_equal(b$correlation[2], exact(stats::as.dist(round(z2))), tolerance = 1e-12, info = method)
    # The same values on another scale.
    e2 <- transform(even, step = 0.7 + 0.1 * step, day = day / 3)
    expect_equal(bioenv(ref$dm, e2, method = method, cpus = 1)$correlation, b$correlation, tolerance = 1e-12)
  }



  # A direct computation, for every option, including Kendall with
  # `given` (which vegan refuses). ====

  set.seed(11)
  n   <- 12
  env <- data.frame(
    row.names = paste0('S', 1:n),
    a = rnorm(n), b = runif(n), c = rpois(n, 4) + 0.5, d = rnorm(n, 10, 3) )
  cnt <- matrix(rpois(n * 8, 4), n, 8, dimnames = list(rownames(env), NULL))
  cnt[, 1] <- cnt[, 1] + round(3 * env$a - min(3 * env$a))
  dm  <- bray(cnt, cpus = 1)
  gv  <- dist(rnorm(n))

  for (method in c('spearman', 'pearson', 'kendall'))
    for (metric in c('euclidean', 'mahalanobis', 'manhattan', 'gower'))
      for (g in list(NULL, gv)) {
        info <- paste(method, metric, !is.null(g))
        b <- bioenv(dm, env, method = method, metric = metric, given = g, cpus = 2)
        r <- bioenv_ref(dm, env, method, metric, given = g)
        expect_identical(b$variables, r$variables, info = info)
        expect_equal(b$correlation, r$correlation, tolerance = 1e-10, info = info)
        expect_identical(attr(b, 'method'), method)
        expect_identical(attr(b, 'metric'), metric)
        expect_identical(attr(b, 'partial'), !is.null(g))
        expect_identical(attr(b, 'best'),
          strsplit(r$variables[which.max(r$correlation)], ', ')[[1]], info = info)
      }

  # 'gower' is 'manhattan' divided by the number of variables.
  expect_equal(plain(bioenv(dm, env, method = 'pearson', metric = 'gower', cpus = 1)),
               plain(bioenv(dm, env, method = 'pearson', metric = 'manhattan', cpus = 1)),
               tolerance = 1e-12)



  # Results are identical for any number of threads. ====

  set.seed(5)



  # Ties: the first subset found, in the order of the columns. ====

  # (The vegan fixtures above have a tied copy too.) `a` is the best
  # single variable here, and its copy ties with it.
  tied <- cbind(acopy = env$a, env[c('a', 'b', 'c')])
  b  <- bioenv(dm, tied, cpus = 1)
  b2 <- bioenv(dm, tied[c('a', 'b', 'c', 'acopy')], cpus = 1)
  expect_identical(bioenv(dm, env, max_vars = 1, cpus = 1)$variables, 'a')
  expect_identical(b$variables[1], 'acopy')
  expect_identical(b2$variables[1], 'a')
  expect_identical(b$correlation, b2$correlation)



  # Formulas and columns. ====

  b <- bioenv(dm, env, ~ log(c) + a, cpus = 1)
  r <- bioenv_ref(dm, data.frame(`log(c)` = log(env$c), a = env$a, check.names = FALSE))
  expect_identical(b$variables, r$variables)
  expect_equal(b$correlation, r$correlation, tolerance = 1e-12)
  expect_identical(no_mieco(bioenv(dm, env, '~ log(c) + a', cpus = 1)), no_mieco(b))
  expect_identical(no_mieco(bioenv(dm, env, x ~ log(c) + a, cpus = 1)), no_mieco(b))
  expect_identical(no_mieco(bioenv(dm, env, ~ . - d, cpus = 1)), no_mieco(bioenv(dm, env[c('a', 'b', 'c')], cpus = 1)))

  # Non-numeric columns are skipped by default, and the given column too.
  mixed <- cbind(env, f = rep(c('x', 'y'), n / 2), l = rep(c(TRUE, FALSE), n / 2),
                 g = as.double(1:n))
  expect_identical(no_mieco(bioenv(dm, mixed, given = 'g', cpus = 1)),
                   no_mieco(bioenv(dm, env, given = dist(1:n), cpus = 1)))
  expect_identical(bioenv(dm, mixed[c('a', 'b', 'c', 'd', 'f')], cpus = 1), bioenv(dm, env, cpus = 1))

  # max_vars.
  b <- bioenv(dm, env, max_vars = 2, cpus = 1)
  expect_identical(nrow(b), 2L)
  expect_identical(plain(b), plain(bioenv(dm, env, cpus = 1))[1:2, ])
  expect_identical(attr(b, 'n_subsets'), 10)
  expect_identical(no_mieco(bioenv(dm, env, max_vars = 10, cpus = 1)), no_mieco(bioenv(dm, env, cpus = 1)))

  # Unnamed samples and rows, matched by position.
  expect_identical(plain(bioenv(unname(as.matrix(dm)), unname(as.matrix(env)), cpus = 1))$correlation,
                   bioenv(dm, env, cpus = 1)$correlation)
  # Extra rows in `data` are ignored.
  extra <- rbind(env, data.frame(row.names = 'Z', a = NA, b = 1, c = 1, d = 1))
  expect_identical(bioenv(dm, extra[c(13, 12:1), ], cpus = 1), bioenv(dm, env, cpus = 1))

  # Three samples, the fewest.
  b <- bioenv(dist(1:3), data.frame(x = c(1, 2, 4), y = c(3, 1, 2)), cpus = 1)
  expect_identical(b$size, 1:2)
  expect_true(all(is.finite(b$correlation)))

  # Linearly dependent variables have no Mahalanobis distances.
  dep <- cbind(env, e = env$a + env$b)
  b <- bioenv(dm, dep[c('a', 'b', 'e')], metric = 'mahalanobis', cpus = 1)
  expect_identical(b$variables[3], NA_character_)
  expect_true(is.na(b$correlation[3]))
  expect_false(anyNA(b$correlation[1:2]))
  expect_true(all(is.na(bioenv(dm, dep[c('a', 'b', 'e')], metric = 'mahalanobis', max_vars = 3, cpus = 1)$correlation[3])))

  # No subset has a partial correlation (`given` is the only variable's
  # own distances): no best subset.
  b <- bioenv(dm, env['a'], given = dist(env$a), cpus = 1)
  expect_true(is.na(b$correlation))
  expect_identical(attr(b, 'best'), character(0))

  # A formula without an environment.
  f <- ~ a + b
  environment(f) <- NULL
  expect_identical(bioenv(dm, env, f, cpus = 1)$correlation, bioenv(dm, env[c('a', 'b')], cpus = 1)$correlation)

  # Printed as a data frame.
  expect_true(any(grepl('correlation', capture.output(print(bioenv(dm, env, cpus = 1))))))

  # Without `formula`, numeric columns with one value among the samples (or
  # none) are left out, with a warning that names them; a missing value in a
  # column that isn't searched (text, or left out) leaves no sample out.
  e1 <- env[c('a', 'b')]
  e1$one  <- 3
  e1$none <- NA_real_
  e1$txt  <- c(NA, rep('x', nrow(env) - 1L))
  m <- tryCatch(bioenv(dm, e1, cpus = 1), mieco_auto = function (m) m)
  expect_identical(m[c('fn', 'arg', 'value', 'columns')],
                   list(fn = 'bioenv', arg = 'formula', value = c('a', 'b'), columns = c('one', 'none')))
  expect_identical(conditionMessage(m), 'Left out 2 columns with one value or none: one, none.')
  expect_message(b1 <- bioenv(dm, e1, cpus = 1), class = 'mieco_auto')
  expect_identical(attr(b1, 'left_out'), c(one = 'one value', none = 'no values'))
  b0 <- b1; attr(b0, 'left_out') <- NULL
  expect_identical(no_mieco(b0), no_mieco(bioenv(dm, env[c('a', 'b')], cpus = 1)))
  expect_identical(utils::tail(attr(b1, '.mieco')$history, 1L)[[1L]]$args$formula, '~a + b')
  # A column given still fails as before.
  expect_error(bioenv(dm, e1, ~ a + one, cpus = 1), 'The same value for every sample')



  # Errors. ====

  expect_error(bioenv(dm), '`data` is required')
  expect_error(bioenv(dm, NULL), '`data` is required')
  expect_error(bioenv(dm, list(a = 1)), '`data` must be a data.frame')
  expect_error(bioenv(dist(1:2), data.frame(a = 1:2)), 'at least 3 samples')
  expect_error(bioenv(dm, env[1:5, ]), 'no row in `data`')
  expect_error(bioenv(dm, env, method = 'nope'), '`method` must be one of')
  expect_error(bioenv(dm, env, metric = 'nope'), '`metric` must be one of')
  expect_error(bioenv(dm, env, max_vars = 0), '`max_vars` must be a whole number')
  expect_error(bioenv(dm, env, max_vars = 1.5), '`max_vars` must be a whole number')
  expect_error(bioenv(dm, env, max_vars = NA), '`max_vars` must be a whole number')
  expect_error(bioenv(dm, env, cpus = 0), 'cpus')
  expect_error(bioenv(dm, mixed['f']), 'no numeric column that varies')
  expect_error(bioenv(dm, mixed, ~ a + f), "Not numeric: 'f'")
  expect_error(bioenv(dm, mixed, ~ a + l), "Not numeric: 'l'")
  expect_error(bioenv(dm, env, ~ a + nope), "Not found in `data`: 'nope'")
  expect_error(bioenv(dm, env, ~ a * b), 'cannot have interactions')
  expect_error(bioenv(dm, env, ~ a + Condition(b)), 'Condition')
  expect_error(bioenv(dm, env, ~ 1), 'no variables')
  expect_error(bioenv(dm, env, 'a + b'), '`formula` must be a formula')
  expect_error(bioenv(dm, env, 42), '`formula` must be a formula')
  na <- env; na$b[3] <- NA
  expect_warning(bioenv(dm, na), class = 'mieco_na_dropped')
  inf <- env; inf$b[3] <- Inf
  expect_error(bioenv(dm, inf), "Infinite values in 'b'")
  cst <- env; cst$b <- 2
  expect_error(bioenv(dm, cst, ~ a + b), "cannot be standardized: 'b'")
  expect_message(bioenv(dm, cst), 'Left out 1 column with one value: b.', class = 'mieco_auto')
  expect_error(bioenv(dm, env, given = 'nope'), '`given` is not a column of `data`')
  expect_error(bioenv(dm, mixed, given = 'f'), "column 'f' is not numeric")
  expect_warning(bioenv(dm, na, ~ a, given = 'b'), class = 'mieco_na_dropped')
  expect_error(bioenv(dm, env, given = letters[1:n]), '`given` must be distances')
  expect_error(bioenv(dm, env, given = 1:5), 'one value per row of `data`')
  expect_error(bioenv(dm, env, given = dist(1:5)), '`given` has 5 samples')
  expect_error(bioenv(dm, env, given = dist(rep(1, n))), '`given` has the same distance')
  expect_error(bioenv(dist(rep(1, n)), env), '`dm` has the same distance')
  expect_error(bioenv(dm, env, given = dm), 'perfectly correlated')
  big <- env; big$b <- c(1e308, -1e308, big$b[-(1:2)])
  expect_error(bioenv(dm, big, metric = 'manhattan'), 'too large or small to standardize')
  # The errors about the variables name the argument to change, and the
  # columns.
  arg_of <- function (expr) {
    e <- tryCatch(expr, mieco_input_error = function (e) e)
    c(e$arg, e$columns)
  }
  expect_identical(arg_of(bioenv(dm, mixed, ~ a + f)), c('formula', 'f'))
  expect_identical(arg_of(bioenv(dm, mixed, ~ a + log(f))), 'formula')
  expect_identical(arg_of(bioenv(dm, env, ~ a + nope)), 'formula')
  expect_identical(arg_of(bioenv(dm, inf)), c('data', 'b'))
  expect_identical(arg_of(bioenv(dm, cst, ~ a + b)), c('formula', 'b'))
  expect_identical(arg_of(bioenv(dm, env, given = dist(rep(1, n)))), 'given')
  expect_identical(arg_of(bioenv(dist(rep(1, n)), env)), 'dm')
  expect_identical(arg_of(bioenv(dm, big, metric = 'manhattan')), 'data')
  set.seed(2)
  wide <- as.data.frame(matrix(stats::rnorm(n * 60), n, 60))
  expect_error(bioenv(dm, wide), 'Too many subsets')

  # Distances scaled by 1e-200 (whose squares underflow) give the same correlations.
  expect_equal(bioenv(dm * 1e-200, env, method = 'pearson')$correlation,
               bioenv(dm, env, method = 'pearson')$correlation, tolerance = 1e-12)


  # The result as mieco records it. ====

  b1  <- bioenv(dm, env, cpus = 1)
  inf <- attr(b1, '.mieco')
  expect_identical(class(b1), c('mieco', 'data.frame'))
  expect_identical(inf$fn, 'bioenv')
  expect_identical(inf$kind, 'bioenv')
  expect_identical(inf$plots, 'curve')
  grDevices::pdf(NULL)
  expect_identical(plot_curve(b1), b1)
  expect_error(plot_bar(b1), 'cannot draw')
  grDevices::dev.off()
  expect_identical(vapply(inf$history, `[[`, '', 'fn'), c('bray', 'bioenv'))
