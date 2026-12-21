#test_that("every method's input, cost and citation are known, and true", {

  wrappers <- list_wrappers()$wrapper
  listed   <- do.call(rbind, lapply(wrappers, function (w) {
    m <- list_methods(w)
    data.frame(wrapper = w, id = m$id, stringsAsFactors = FALSE) }))

  # One row of METHOD_INFO per method, and none for a method that is gone.
  key <- function (d) paste(d$wrapper, d$id)
  expect_identical(sort(key(METHOD_INFO)), sort(key(listed)))
  expect_false(anyDuplicated(key(METHOD_INFO)) > 0)

  # Every method has a tier and a sentence on when to use it (METHOD_GUIDE,
  # as the owner approved them), and the listers show them.
  expect_identical(sort(key(METHOD_GUIDE)), sort(key(listed)))
  expect_false(anyDuplicated(key(METHOD_GUIDE)) > 0)
  expect_true(all(METHOD_GUIDE$tier %in% c('recommended', 'standard', 'specialist')))
  expect_true(all(grepl('^[A-Z].{20,160}[.]$', METHOD_GUIDE$use_when)),
              info = paste(METHOD_GUIDE$id[!grepl('^[A-Z].{20,160}[.]$', METHOD_GUIDE$use_when)], collapse = ' '))
  for (w in wrappers) {
    m <- list_methods(w)
    expect_true(all(m$tier %in% c('recommended', 'standard', 'specialist')), info = w)
    expect_true(all(nzchar(m$use_when)), info = w)
  }
  expect_identical(list_da_tests()$tier[list_da_tests()$id == 'ancombc2'], 'recommended')
  expect_true(all(c('tier', 'use_when') %in% names(mieco_schema('da_test')$params[[2]]$choices[[1]])))

  inputs <- c('counts', 'abundances', 'proportions', 'absolute', 'distances', 'values')
  expect_true(all(METHOD_INFO$input %in% inputs))
  expect_true(all(grepl('^(n(\\^[0-9.]+)?)?( ?p(\\^[0-9.]+)?)?$|^1$', METHOD_INFO$cost)),
              info = paste(METHOD_INFO$id[!grepl('^(n(\\^[0-9.]+)?)?( ?p(\\^[0-9.]+)?)?$|^1$', METHOD_INFO$cost)], collapse = ' '))
  keys <- unlist(strsplit(METHOD_INFO$citation[!is.na(METHOD_INFO$citation)], ' '))
  expect_true(all(keys %in% names(REFERENCES)), info = paste(setdiff(keys, names(REFERENCES)), collapse = ' '))
  expect_identical(unique(METHOD_INFO$input[METHOD_INFO$wrapper %in% c('dist_ord', 'dist_test')]), 'distances')
  expect_identical(unique(METHOD_INFO$input[METHOD_INFO$wrapper == 'alpha_test']), 'values')

  # Every lister shows the columns, before the standard last ones, and the
  # schema's choices carry them.
  for (w in wrappers) {
    m <- list_methods(w)
    expect_true(all(METHOD_INFO_COLS %in% names(m)), info = w)
    expect_identical(tail(names(m), 3), c('seed', 'tree', 'added'), info = w)
    expect_true(is.logical(m$continuous) && is.logical(m$covariates) && is.logical(m$blocked) &&
                is.logical(m$draws) && is.logical(m$cpus), info = w)
    expect_true(all(m$random %in% c('none', 'intercept', 'slopes')), info = w)
  }
  expect_true(all(METHOD_INFO_COLS %in% names(list_metrics())))
  expect_true(all(METHOD_INFO_COLS %in% names(list_norms())))
  ch <- mieco_schema('da_test')$params[[2]]$choices
  expect_true(all(METHOD_INFO_COLS %in% names(ch[[1]])))

  # What some rows say, from the functions themselves.
  da <- list_da_tests()
  expect_identical(da$random[da$id == 'linda'], 'intercept')
  expect_identical(da$random[da$id == 'da_lm'], 'slopes')
  expect_identical(da$covariates[da$id == 'da_ttest'], FALSE)
  dt <- list_dist_tests()
  expect_identical(dt$blocked[dt$id == 'permanova'], TRUE)
  expect_identical(dt$continuous[dt$id == 'mantel'], TRUE)
  expect_identical(dt$continuous[dt$id == 'anosim'], FALSE)

  # `input` generalises the old flags.
  mt <- list_metrics()
  expect_identical(mt$int_only[!is.na(mt$int_only) & mt$div == 'alpha'],
                   mt$input[!is.na(mt$int_only) & mt$div == 'alpha'] == 'counts')
  expect_identical(da$zero_free_ok, da$input != 'counts')


  # `input` still describes what each method does (data-raw/method_input.r).
  set.seed(1)
  n <- 30; p <- 12
  x <- matrix(rpois(n * p, rep(exp(seq(1, 4, length.out = p)), each = n)), n, p,
              dimnames = list(paste0('S', seq_len(n)), paste0('F', seq_len(p))))
  x[, 1] <- x[, 1] + 1L
  meta  <- data.frame(row.names = rownames(x), grp = rep(c('a', 'b'), n / 2),
                      cc = rep(c('c', 'c', 'x', 'x'), length.out = n))
  nodes <- paste0(colnames(x), ':', round(runif(p, 0.1, 1), 3))
  while (length(nodes) > 1L) {
    i <- sample(length(nodes), 2L)
    nodes <- c(nodes[-i], paste0('(', nodes[i[1]], ',', nodes[i[2]], '):', round(runif(1, 0.1, 1), 3)))
  }
  tree <- read_tree(paste0(sub(':[0-9.]+$', '', nodes), ';'))
  k    <- sample(2:5, n, replace = TRUE)

  run_method <- function (w, row, x) {
    tr <- if (isTRUE(row$tree)) list(tree = tree)
    g  <- if (row$design == 'none') NULL else 'grp'
    suppressWarnings(switch(w,
      alpha_div     = do.call(alpha_div, c(list(x, row$id, cpus = 1L), tr)),
      beta_div      = do.call(beta_div,  c(list(x, row$id, cpus = 1L), tr)),
      normalize     = normalize(x, row$id, cpus = 1L),
      replace_zeros = replace_zeros(x, row$id),
      batch_correct = if (row$id == 'percentile_norm')
                        batch_correct(x, row$id, 'grp', data = meta, groups = 'cc', control = 'c', min_controls = 3L, cpus = 1L)
                      else batch_correct(x, row$id, 'grp', data = meta, cpus = 1L),
      feature_assoc = feature_assoc(x, row$id, cpus = 1L),
      count_ord     = do.call(count_ord, c(list(x, row$id, g, meta, cpus = 1L), tr)),
      da_test       = da_test(x, row$id, 'grp', meta, seed = 1, cpus = 1L) ))
  }
  values <- function (r) {
    r <- if (is.list(r)) r else list(r)
    suppressWarnings(as.numeric(unlist(lapply(r, function (v) if (is.numeric(v)) unclass(v)))))
  }

  for (w in c('alpha_div', 'beta_div', 'normalize', 'replace_zeros', 'batch_correct',
              'feature_assoc', 'count_ord', 'da_test')) {
    m <- list_methods(w)
    for (i in seq_len(nrow(m))) {
      row  <- m[i, ]
      info <- paste(w, row$id, row$input)
      frac <- tryCatch(run_method(w, row, x + 0.5), error = function (e) e)
      declared <- isTRUE(row$int_only) || identical(row$zero_free_ok, FALSE)
      if (row$input == 'counts') {
        expect_true(inherits(frac, 'error') || declared, info = info)
        next
      }
      expect_false(inherits(frac, 'error'), info = info)
      a <- values(run_method(w, row, x + 1L))
      b <- values(run_method(w, row, (x + 1L) * k))
      invariant <- length(a) == length(b) && length(a) > 0 && isTRUE(all.equal(a, b, tolerance = 1e-6))
      expect_identical(invariant, row$input == 'proportions', info = info)
    }
  }

#})
