#test_that("mieco_schema() can't drift from the code", {

  # plans/fn_schema.md, "The schema can't drift from the code". Every test
  # below fails with the function and argument named, so that a change to
  # an export, a formal, a default, a choice or a limit that the schema
  # doesn't know is caught here.

  ns     <- asNamespace('mieco')
  schema <- mieco_schema()
  fns    <- names(schema)

  nsl    <- readLines(system.file('NAMESPACE', package = 'mieco'))
  s3     <- ns[['.__NAMESPACE__.']][['S3methods']]
  plots  <- sort(s3[s3[, 1L] == 'plot', 3L])
  exps   <- sort(getNamespaceExports(ns))


  # 1. Coverage: every export and plot() method, every formal, nothing else.

  expect_identical(sort(fns), sort(c(exps, plots)))

  missing <- character(0)
  for (fn in fns)
    for (a in names(formals(get(fn, ns))))
      if (is.null(schema_spec(fn, a))) missing <- c(missing, paste0(fn, '$', a))
  expect_identical(missing, character(0), info = 'formals without a spec')

  stale <- character(0)
  for (fn in names(FN_PARAMS)) {
    if (!fn %in% fns) { stale <- c(stale, fn); next }
    stale <- c(stale, paste0(fn, '$', setdiff(names(FN_PARAMS[[fn]]), names(formals(get(fn, ns))))))
  }
  stale <- c(stale, paste0('PARAM_SPECS$', setdiff(names(PARAM_SPECS),
    unlist(lapply(fns, function (f) names(formals(get(f, ns))))))))
  stale <- stale[!grepl('\\$$', stale)]
  expect_identical(stale, character(0), info = 'specs for formals that no longer exist')

  expect_identical(sort(names(FN_RETURNS)), sort(exps), info = 'FN_RETURNS covers the exports')
  expect_true(all(names(FN_RULES) %in% fns))
  for (fn in names(FN_RULES))
    for (r in FN_RULES[[fn]])
      expect_true(all(c(r$one_of, r$any_of, r$requires, r$forbids) %in% names(formals(get(fn, ns)))), info = fn)


  # 2. Each entry matches formals(): names, order and defaults.

  for (fn in fns) {
    e    <- schema[[fn]]
    fmls <- formals(get(fn, ns))
    expect_identical(vapply(e$params, `[[`, '', 'name'), as.character(names(fmls)), info = fn)
    for (p in e$params) {
      info <- paste0(fn, '$', p$name)
      expect_true(nzchar(p$desc), info = info)
      if (p$name == '...') next
      if (identical(fmls[[p$name]], quote(expr = ))) { expect_true(isTRUE(p$required), info = info); next }
      fml  <- fmls[[p$name]]
      if (!is.null(p$default_expr)) {
        expect_identical(p$default_expr, paste(deparse(fml), collapse = ' '), info = info)
        next
      }
      val <- if (is.call(fml) && identical(fml[[1L]], quote(`~`))) paste(deparse(fml), collapse = ' ')
             else eval(fml, baseenv())
      if (p$type == 'choice' && is.atomic(val) && length(val) > 1L && identical(p$max_n, 1L))
        val <- val[[1L]]
      expect_identical(p$default, val, info = info)

      # A default is a valid value.
      if (is.null(val)) { expect_false(is.null(p$null), info = info); next }
      if (p$type == 'choice' && is.null(p$from) && !'logical' %in% p$forms)
        expect_true(all(val %in% p$choices), info = info)
      if (p$type == 'choice' && !is.null(p$from))
        expect_true(all(val %in% vapply(p$choices, `[[`, '', 'id')), info = info)
      if (p$type %in% c('integer', 'number') && is.numeric(val) && all(is.finite(val))) {
        if (!is.null(p[['min']])) expect_true(all(if (isTRUE(p$exclusive_min)) val > p[['min']] else val >= p[['min']]), info = info)
        if (!is.null(p[['max']])) expect_true(all(if (isTRUE(p$exclusive_max)) val < p[['max']] else val <= p[['max']]), info = info)
      }
      if (p$type == 'logical' && !length(p$forms)) expect_true(is.logical(val), info = info)
    }
  }


  # 3. Only plain data: lists, character, numeric and logical vectors and
  # NULLs, which any JSON library writes.

  plain <- function (x) {
    if (is.null(x)) return (TRUE)
    if (is.list(x)) return (is.null(attributes(x)) || identical(names(attributes(x)), 'names')) &&
                           all(vapply(x, plain, logical(1)))
    (is.character(x) || is.numeric(x) || is.logical(x)) &&
      (is.null(attributes(x)) || identical(names(attributes(x)), 'names'))
  }
  for (fn in fns) expect_true(plain(schema[[fn]]), info = fn)


  # 4. Every function's probe call (schema_probes.r) runs, and returns what
  # FN_RETURNS says.

  source('schema_probes.r', local = TRUE)
  fx <- schema_fixtures()
  expect_identical(sort(names(SCHEMA_PROBES)), sort(exps))

  grDevices::pdf(NULL)
  results <- list()
  for (fn in names(SCHEMA_PROBES)) {
    r <- tryCatch(suppressWarnings(eval(SCHEMA_PROBES[[fn]], fx)), error = function (e) e)
    expect_false(inherits(r, 'error'), info = paste(fn, if (inherits(r, 'error')) conditionMessage(r)))
    if (inherits(r, 'error')) next
    results[[fn]] <- r
    expect_identical(class(r)[[1L]], FN_RETURNS[[fn]][[1L]], info = fn)
    mieco_cls <- function (k) k[startsWith(k, 'mieco_')]
    expect_identical(mieco_cls(class(r)), mieco_cls(FN_RETURNS[[fn]]), info = fn)
  }

  # A plot() method's probe plots the first probe result of its class.
  plot_probe <- function (fn) {
    k   <- sub('^plot\\.', '', fn)
    hit <- names(results)[vapply(results, function (r) class(r)[[1L]] == k, logical(1))]
    if (!length(hit)) hit <- names(results)[vapply(results, function (r) inherits(r, k), logical(1))]
    if (!length(hit)) return (NULL)
    as.call(list(as.name(fn), results[[hit[[1L]]]]))
  }

  probe <- function (fn) {
    if (startsWith(fn, 'plot.')) return (plot_probe(fn))
    cl <- SCHEMA_PROBES[[fn]]
    if (identical(cl[[1L]], quote(suppressWarnings))) cl <- cl[[2L]]
    match.call(get(fn, ns), cl)   # every argument named, so any can be set
  }


  # 5. Choices and limits, against the functions: each listed choice runs,
  # an unlisted value fails, and so do values just outside each limit.
  # SCHEMA_PROBE_SKIP lists the checks a probe can't make, with the reason.

  run <- function (cl) tryCatch({ suppressWarnings(eval(cl, fx)); NULL }, error = function (e) conditionMessage(e))

  for (fn in fns) {

    cl <- probe(fn)
    expect_false(is.null(cl), info = paste(fn, 'has no probe'))
    if (is.null(cl)) next
    base <- run(cl)
    expect_null(base, info = paste(fn, base))
    if (!is.null(base)) next

    for (p in schema[[fn]]$params) {

      if (isTRUE(p$r_only) || p$name == '...') next
      key  <- paste0(fn, '$', p$name)
      skip <- SCHEMA_PROBE_SKIP[[key]]
      if ('all' %in% skip) next

      # An argument that has an effect only `when` others are set is
      # checked with them set: `is` to its first value. One that needs
      # another argument given (`not_null`) is left to the function's own
      # tests.
      pcl <- cl
      if (length(p$when)) {
        if (any(vapply(p$when, function (w) isTRUE(w$not_null), logical(1)))) next
        for (w in p$when) pcl[w$param] <- list(w$is[[1L]])
        e <- run(pcl)
        expect_null(e, info = paste0(key, ': the probe fails with its `when` set: ', e))
        if (!is.null(e)) next
      }

      # Probes have their samples in rows.
      if (p$name == 'margin') skip <- c(skip, '"2"')

      set  <- function (v) { c2 <- pcl; c2[p$name] <- list(v); c2 }
      check <- function (what, value, ok) {
        if (what %in% skip) return (invisible())
        e <- run(set(value))
        if (ok) expect_null(e, info = paste0(key, ' rejects ', what, ' (', format(value), '): ', e))
        else    expect_false(is.null(e), info = paste0(key, ' accepts ', what, ' (', format(value), ')'))
      }

      if (p$type == 'choice' && is.null(p$from)) {
        for (v in p$choices) check(paste0('"', v, '"'), v, TRUE)
        check('unlisted', if (is.numeric(p$choices)) 99 else 'zz_not_a_choice', FALSE)
      }

      if (p$type %in% c('integer', 'number')) {
        step <- if (p$type == 'integer') 1 else 1e-6
        if (!is.null(p[['min']])) {
          check('below min', if (isTRUE(p$exclusive_min)) p[['min']] else p[['min']] - step, FALSE)
          if (!isTRUE(p$exclusive_min)) check('min', p[['min']], TRUE)
        }
        if (!is.null(p[['max']])) {
          check('above max', if (isTRUE(p$exclusive_max)) p[['max']] else p[['max']] + step, FALSE)
          if (!isTRUE(p$exclusive_max)) check('max', p[['max']], TRUE)
        }
      }
    }
  }
  grDevices::dev.off()


  # 6. Selectors' choices are their registries' rows, and every row's id
  # is accepted by the wrapper's matcher.

  for (from in names(SCHEMA_REGISTRIES)) {
    ids <- vapply(registry_choices(from), `[[`, '', 'id')
    expect_identical(ids, registry_rows(from)$id, info = from)
    for (id in ids) expect_identical(SCHEMA_MATCHERS[[from]](id), id, info = paste(from, id))
  }
  e <- mieco_schema('da_test')$params[[2]]
  expect_identical(e$name, 'test')
  expect_identical(e$from, 'da_tests')
  expect_identical(vapply(e$choices, `[[`, '', 'id'), list_da_tests('id'))
  expect_true(all(c('design', 'effect', 'zero_free_ok', 'fn') %in% names(e$choices[[1]])))


  # 7. The validators read their limits from the specs.

  expect_error(pcoa(bray(mieco::ex_counts), n_axes = 0), class = 'mieco_input_error')
  expect_error(rarefy(mieco::ex_counts, depth = 10, seed = 2^31), 'between -2147483647 and 2147483647')
  expect_error(alpha_div(mieco::ex_counts, 'hill', q = -1), 'at least 0')
  expect_error(bwpd(mieco::ex_counts, mieco::ex_tree, theta = 2), 'between 0 and 1')

#})
