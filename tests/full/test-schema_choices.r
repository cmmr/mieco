#test_that("every choice the schema offers is one its function takes", {

  # plans/fn_schema.md, "Choices the functions take". Every choice of every
  # `choice` argument of every function, a registry's (`norm`, `metric`,
  # `test`, `method`, `zeros`, ...) as well as fixed ones, is run through
  # the function's probe (schema_probes.r), with the probe's other
  # arguments, any `when` of the argument met and the function's rules
  # kept. A choice the function refuses must be one that mieco_resolve()
  # rules out for the same call (marked in its `choices`, or a problem that
  # the probe's own call doesn't have), or be listed in SCHEMA_PROBE_SKIP
  # with the reason the probe can't take it. The other way round, each row
  # of a registry that the schema leaves out of a function's choices
  # (`subset`) must be refused by the function.

  source('schema_probes.r', local = TRUE)
  fx <- schema_fixtures()
  ns <- asNamespace('mieco')

  run <- function (cl) tryCatch({ suppressWarnings(suppressMessages(eval(cl, fx))); NULL },
                                error = function (e) conditionMessage(e))

  # The call as a web caller would make it: its arguments that a form can
  # give, those it supplies itself (`supplies`), and a summary of its data.
  resolve <- function (fn, cl, specs) {
    args <- list()
    sup  <- character(0)
    ev   <- function (nm) if (nm %in% names(cl)) tryCatch(eval(cl[[nm]], fx), error = function (e) NULL)
    for (nm in setdiff(names(cl)[-1L], '')) {
      s <- specs[[nm]]
      if (is.null(s) || nm == '...') next
      if (isTRUE(s$r_only)) { sup <- c(sup, nm); next }
      v <- ev(nm)
      if (inherits(v, 'formula')) v <- paste(deparse(v), collapse = ' ')
      if (is.atomic(v) && !is.null(v)) args[[nm]] <- v
    }
    tab  <- ev('counts')
    meta <- ev('data')
    tree <- ev('tree')
    info <- tryCatch(mieco_data(
      if (is.matrix(tab) && is.numeric(tab)) tab,
      if (is.data.frame(meta)) meta,
      if (inherits(tree, 'phylo')) tree ), error = function (e) NULL)
    mieco_resolve(fn, args, info, supplies = sup)
  }
  msgs <- function (r) vapply(r$problems, `[[`, '', 'message')

  grDevices::pdf(NULL)
  n_runs <- 0L
  for (fn in names(SCHEMA_PROBES)) {

    cl <- SCHEMA_PROBES[[fn]]
    if (identical(cl[[1L]], quote(suppressWarnings))) cl <- cl[[2L]]
    cl    <- match.call(get(fn, ns), cl)
    entry <- mieco_schema(fn)
    specs <- stats::setNames(entry$params, vapply(entry$params, `[[`, '', 'name'))

    for (p in entry$params) {

      if (p$type != 'choice' || isTRUE(p$r_only)) next
      key  <- paste0(fn, '$', p$name)
      skip <- SCHEMA_PROBE_SKIP[[key]]
      if ('all' %in% skip) next

      # Its `when` met (as in test-mieco_schema.r): `is` its first value; an
      # argument that needs another given is left to the function's tests.
      pcl <- cl
      if (any(vapply(p$when, function (w) isTRUE(w$not_null), logical(1)))) next
      for (w in p$when) {
        if (!is.null(w$any)) w <- w$any[[1L]]
        if (!is.null(w[['is']])) pcl[w$param] <- list(w[['is']][[1L]])
        else if (isTRUE(w$is_null) && w$param %in% names(pcl)) pcl[[w$param]] <- NULL
      }
      set <- function (v) {
        c2 <- pcl
        c2[p$name] <- list(v)
        if (fn %in% names(FN_RULES)) c2 <- schema_rules_keep(fn, c2, p$name, entry, fx)
        c2
      }

      reg  <- !is.null(p$from)
      ids  <- if (reg) vapply(p$choices, `[[`, '', 'id') else p$choices
      base <- NULL
      for (v in ids) {
        if (paste0('"', v, '"') %in% skip) next
        # Probes have their samples in rows.
        if (p$name == 'margin' && identical(as.integer(v), 2L)) next
        c2 <- set(v)
        n_runs <- n_runs + 1L
        e  <- run(c2)
        if (is.null(e)) next
        # Refused: mieco_resolve() must rule it out.
        if (is.null(base)) base <- msgs(resolve(fn, pcl, specs))
        r   <- resolve(fn, c2, specs)
        why <- r$choices[[p$name]][[as.character(v)]]
        new <- setdiff(msgs(r), base)
        expect_true(!is.null(why) || length(new) > 0L, info = paste0(
          key, ' offers "', v, '", which ', fn, '() refuses and mieco_resolve() allows: ', e ))
      }

      # A registry's rows left out: refused.
      if (reg && !is.null(p$from) && length(setdiff(registry_rows(p$from)$id, ids))) {
        for (v in setdiff(registry_rows(p$from)$id, ids)) {
          if (paste0('"', v, '"') %in% skip) next
          n_runs <- n_runs + 1L
          expect_false(is.null(run(set(v))), info = paste0(key, ' leaves out "', v, '", which ', fn, '() takes'))
        }
      }
    }
  }
  grDevices::dev.off()
  expect_true(n_runs > 3000L)

  # The wrappers' own `norm`, with each of their metrics (that need no
  # tree): refused exactly when mieco_resolve() rules the norm out.
  for (w in c('alpha_div', 'beta_div')) {
    div <- if (w == 'alpha_div') 'alpha' else 'beta'
    ms  <- list_metrics(div = div, phylo = FALSE, val = 'id')
    for (m in ms) {
      r <- mieco_resolve(w, list(metric = m), mieco_data(fx$cz))
      for (n in list_norms('id')) {
        e <- run(as.call(list(as.name(w), quote(cz), m, norm = n, cpus = 1L)))
        why <- r$choices$norm[[n]]
        if (paste0(m, '$"', n, '"') %in% SCHEMA_PROBE_SKIP[[paste0(w, '$metric')]]) next
        expect_identical(!is.null(e), !is.null(why), info = paste0(
          w, '(metric = "', m, '", norm = "', n, '"): ', if (is.null(e)) 'runs' else paste('fails:', e),
          '; mieco_resolve() ', if (is.null(why)) 'allows it' else paste('says:', why) ))
      }
    }
  }

  # The norms of FN_NORMS are rows of list_norms(), offered in its order.
  for (fn in names(FN_NORMS)) {
    ids <- FN_NORMS[[fn]]
    if (is.function(ids)) ids <- ids()
    expect_true(all(ids %in% list_norms('id')), info = fn)
    p <- Filter(function (p) p$name == 'norm', mieco_schema(fn)$params)[[1L]]
    expect_identical(vapply(p$choices, `[[`, '', 'id'), intersect(list_norms('id'), ids), info = fn)
  }

  # A metric that takes only some norms has its rule under the wrappers.
  expect_identical(sort(intersect(names(FN_NORMS), list_metrics(div = 'beta', val = 'id'))), sort(BETA_METRIC_NORMS))
  expect_identical(intersect(names(FN_NORMS), list_metrics(div = 'alpha', val = 'id')), character(0))

  # A choice ruled out by a rule is marked, with the reason, and refused.
  r <- mieco_resolve('maaslin2', list(groups = 'g', transform = 'log'))
  expect_true(grepl('can\'t be "clr"', r$choices$norm$clr, fixed = TRUE))
  expect_null(r$choices$norm$percent)
  expect_null(r$choices$norm$chord)    # not offered at all
  expect_false('chord' %in% names(r$choices$norm))
  expect_error(mieco_check('maaslin2', list(groups = 'g', norm = 'clr')), 'clr', class = 'mieco_input_error')
  expect_true(mieco_resolve('maaslin2', list(groups = 'g', norm = 'clr', transform = 'none'))$ok)
  r <- mieco_resolve('maaslin2', list(groups = 'g', norm = 'clr'))
  expect_true(grepl('clr', r$choices$transform$log, fixed = TRUE))
  expect_null(r$choices$transform$none)
  expect_true(grepl('"percent" or "none"', r$choices$transform$logit, fixed = TRUE))
  r <- mieco_resolve('varpart', list(chisquare = TRUE))
  expect_null(r$choices$norm$none)
  expect_true(grepl('chisquare', r$choices$norm$hellinger))
  expect_error(mieco_check('varpart', list(chisquare = TRUE, norm = 'hellinger')), class = 'mieco_input_error')
  r <- mieco_resolve('beta_partition', list(index = 'sorensen'))
  expect_true(!is.null(r$choices$norm$percent))
  expect_null(mieco_resolve('beta_partition', list(index = 'bray'))$choices$norm$percent)
  expect_error(mieco_check('core_features', list(norm = 'clr')), 'must be one of', class = 'mieco_input_error')
  expect_false(mieco_resolve('core_features', list(norm = 'clr'), supplies = 'counts')$ok)

#})
