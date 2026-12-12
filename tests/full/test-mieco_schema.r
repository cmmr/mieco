#test_that("mieco_schema() can't drift from the code", {

  # plans/fn_schema.md, "The schema can't drift from the code". Every test
  # below fails with the function and argument named, so that a change to
  # an export, a formal, a default, a choice or a limit that the schema
  # doesn't know is caught here. The plot_*() functions' entries list, per
  # kind of result, the arguments of that kind's drawing function,
  # plot_mieco_<kind>(); they are checked the same way.

  ns      <- asNamespace('mieco')
  schema  <- mieco_schema()
  fns     <- names(schema)

  exps    <- sort(getNamespaceExports(ns))
  routers <- paste0('plot_', setdiff(PLOT_NAMES, 'tree'))
  kinds   <- plot_kinds()
  drawers <- paste0('plot_mieco_', kinds)
  drawer_args <- function (d) setdiff(names(formals(get(d, ns))), c('x', 'type'))


  # 1. Coverage: every export, every formal, nothing else; every argument
  # of every drawing function.

  expect_identical(sort(fns), exps)
  expect_true(all(routers %in% exps))
  expect_true(all(paste0('plot_', PLOT_NAMES) %in% exps))

  missing <- character(0)
  for (fn in fns)
    for (a in names(formals(get(fn, ns))))
      if (is.null(schema_spec(fn, a))) missing <- c(missing, paste0(fn, '$', a))
  for (d in drawers)
    for (a in drawer_args(d))
      if (is.null(schema_spec(d, a))) missing <- c(missing, paste0(d, '$', a))
  expect_identical(missing, character(0), info = 'formals without a spec')

  stale <- character(0)
  for (fn in names(FN_PARAMS)) {
    if (!fn %in% c(fns, drawers)) { stale <- c(stale, fn); next }
    stale <- c(stale, paste0(fn, '$', setdiff(names(FN_PARAMS[[fn]]), names(formals(get(fn, ns))))))
  }
  used  <- unlist(c(lapply(fns, function (f) names(formals(get(f, ns)))), lapply(drawers, drawer_args)))
  stale <- c(stale, paste0('PARAM_SPECS$', setdiff(names(PARAM_SPECS), used)))
  stale <- stale[!grepl('\\$$', stale)]
  expect_identical(stale, character(0), info = 'specs for formals that no longer exist')

  expect_identical(sort(names(FN_RETURNS)), sort(setdiff(exps, routers)), info = 'FN_RETURNS covers the exports')
  expect_true(all(names(FN_RULES) %in% fns))
  expect_true(all(names(DATA_RULES) %in% fns))
  expect_true(all(names(FN_NEEDS) %in% fns))
  for (fn in union(names(FN_RULES), names(DATA_RULES)))
    for (r in c(FN_RULES[[fn]], DATA_RULES[[fn]])) {
      els <- c(r$when, as.list(r$one_of), as.list(r$any_of), as.list(r$requires), as.list(r$forbids))
      # An `any`'s arguments are its conditions'.
      nms <- unlist(lapply(els, function (x)
        if (!is.list(x)) x else if (!is.null(x$any)) vapply(x$any, `[[`, '', 'param') else x$param ))
      expect_true(all(nms %in% names(formals(get(fn, ns)))), info = fn)
    }

  # Every kind's plots are plot_*() functions, whose entries list the kind;
  # every kind's page exists and describes its arguments.
  expect_true(all(names(PLOT_PAGES) %in% kinds))
  for (k in kinds) {
    expect_true(all(kind_plots(k) %in% PLOT_NAMES), info = k)
    expect_true(plot_page(k) %in% names(rd_pages()), info = paste(k, plot_page(k)))
    for (p in kind_plots(k))
      expect_true(k %in% names(schema[[paste0('plot_', p)]]$kinds), info = paste(k, p))
  }
  for (k in names(MIECO_PLOTS))
    expect_true(all(MIECO_PLOTS[[k]] %in% kind_plots(k)), info = k)
  for (fn in paste0('plot_', PLOT_NAMES)) {
    e <- schema[[fn]]
    expect_identical(e$plot, sub('^plot_', '', fn), info = fn)
    expect_true(length(e$kinds) > 0L, info = fn)
    expect_identical(names(e$kinds), plot_kinds_of(e$plot), info = fn)
  }


  # 2. Each entry matches formals(): names, order and defaults. So does
  # each kind's arguments under a plot function, which are the drawing
  # function's (those that its `when` on `type` keeps).

  check_param <- function (p, fml, info) {
    expect_true(nzchar(p$desc), info = info)
    if (p$name == '...') return (invisible())
    if (identical(fml, quote(expr = ))) { expect_true(isTRUE(p$required), info = info); return (invisible()) }
    if (!is.null(p$default_expr)) {
      expect_identical(p$default_expr, paste(deparse(fml), collapse = ' '), info = info)
      return (invisible())
    }
    val <- if (is.call(fml) && identical(fml[[1L]], quote(`~`))) paste(deparse(fml), collapse = ' ')
           else eval(fml, baseenv())
    if (p$type == 'choice' && is.atomic(val) && length(val) > 1L && identical(p$max_n, 1L))
      val <- val[[1L]]
    expect_identical(p$default, val, info = info)

    # A default is a valid value; "auto" says what it chooses.
    if (is.null(val)) { expect_false(is.null(p$null), info = info); return (invisible()) }
    if (identical(p$default, 'auto')) {
      expect_true(is.character(p$auto) && grepl('"auto"', p$auto, fixed = TRUE), info = info)
      if (!'auto' %in% unlist(p$choices)) return (invisible())
    }
    else expect_null(p$auto, info = info)
    if (p$type == 'choice' && is.null(p$from) && !'logical' %in% p$forms)
      expect_true(all(val %in% p$choices), info = info)
    if (p$type == 'choice' && !is.null(p$from))
      expect_true(all(val %in% vapply(p$choices, `[[`, '', 'id')), info = info)
    if (p$type %in% c('integer', 'number') && is.numeric(val) && all(is.finite(val))) {
      if (!is.null(p[['min']])) expect_true(all(if (isTRUE(p$exclusive_min)) val > p[['min']] else val >= p[['min']]), info = info)
      if (!is.null(p[['max']])) expect_true(all(if (isTRUE(p$exclusive_max)) val < p[['max']] else val <= p[['max']]), info = info)
    }
    if (p$type == 'logical' && !length(p$forms)) expect_true(is.logical(val), info = info)
    invisible()
  }

  for (fn in fns) {
    e    <- schema[[fn]]
    fmls <- formals(get(fn, ns))
    expect_identical(vapply(e$params, `[[`, '', 'name'), as.character(names(fmls)), info = fn)
    for (p in e$params) check_param(p, fmls[[p$name]], paste0(fn, '$', p$name))

    for (k in names(e$kinds)) {
      ke   <- e$kinds[[k]]
      fmls <- formals(get(paste0('plot_mieco_', k), ns))
      nms  <- vapply(ke$args, `[[`, '', 'name')
      info <- paste0(fn, '$kinds$', k)
      expect_identical(nms, intersect(drawer_args(paste0('plot_mieco_', k)), nms), info = info)
      expect_identical(ke$page, plot_page(k), info = info)
      expect_identical(ke$plots, kind_plots(k), info = info)
      expect_identical(ke$default, identical(kind_plots(k)[[1L]], e$plot), info = info)
      for (p in ke$args) {
        check_param(p, fmls[[p$name]], paste0(info, '$', p$name))
        expect_false(any(vapply(p$when, function (w) identical(w$param, 'type'), logical(1))), info = info)
      }
      # An argument left out is one whose `when` on `type` leaves this plot out.
      for (nm in setdiff(drawer_args(paste0('plot_mieco_', k)), nms)) {
        w <- schema_spec(paste0('plot_mieco_', k), nm)$when
        expect_true(any(vapply(w, function (c) identical(c$param, 'type') && !e$plot %in% c$is, logical(1))),
                    info = paste0(info, ' leaves out ', nm))
      }
    }
  }

  # Every `when` on `type` of a drawing function names plots of its kind.
  for (k in kinds)
    for (nm in drawer_args(paste0('plot_mieco_', k)))
      for (w in schema_spec(paste0('plot_mieco_', k), nm)$when)
        if (identical(w$param, 'type'))
          expect_true(any(w$is %in% kind_plots(k)), info = paste0(k, '$', nm))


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

  # And plain text: no field of any entry (descriptions, notes, choices,
  # the kinds' arguments) holds help-page markup, a backslash or a LaTeX
  # group, which a web form would show as they are.
  texts <- function (x, path) {
    if (is.list(x)) return (unlist(lapply(seq_along(x), function (i)
      texts(x[[i]], paste0(path, '$', if (length(names(x)) && nzchar(names(x)[[i]])) names(x)[[i]] else i)))))
    if (is.character(x)) stats::setNames(x, rep(path, length(x)))
  }
  all_text <- unlist(lapply(fns, function (fn) texts(schema[[fn]], fn)))
  marked   <- all_text[grepl('\\', all_text, fixed = TRUE) | grepl('[_^]\\{', all_text)]
  expect_identical(length(marked), 0L, info = paste(names(marked), marked, sep = ': ', collapse = '\n'))

  # The maths of the help pages, as text.
  expect_identical(latex_plain('samples \\times features'), paste0('samples ', intToUtf8(0xd7), ' features'))
  expect_identical(latex_plain('|r| \\ge t'), paste0('|r| ', intToUtf8(0x2265), ' t'))
  expect_identical(latex_plain('\\lambda_{\\max}'), paste0(intToUtf8(0x3bb), '_max'))
  expect_identical(latex_plain('(50 / G)^{1/3}'), '(50 / G)^(1/3)')
  expect_identical(latex_plain('\\sqrt{n_g / (n_g - 1)}'), paste0(intToUtf8(0x221a), '(n_g / (n_g - 1))'))
  expect_identical(latex_plain('\\sqrt{\\tau_{ij}}'), paste0(intToUtf8(0x221a), '(', intToUtf8(0x3c4), '_ij)'))
  expect_identical(latex_plain('|\\textrm{RC}_{\\textrm{bray}}|'), '|RC_bray|')
  expect_identical(latex_plain('\\mathrm{log2\\_fc} \\pm z\\,\\mathrm{lfc\\_se}'),
                   paste0('log2_fc ', intToUtf8(0xb1), ' z lfc_se'))
  expect_identical(latex_plain('\\lceil \\log_2 N + 1 \\rceil'), paste0(intToUtf8(0x2308), ' log_2 N + 1 ', intToUtf8(0x2309)))
  expect_identical(latex_plain('\\|\\beta\\|_2^2'), paste0(intToUtf8(0x2016), intToUtf8(0x3b2), intToUtf8(0x2016), '_2^2'))
  expect_identical(latex_plain('\\foo{x}'), 'foox')
  sxf <- paste0('samples ', intToUtf8(0xd7), ' features')
  expect_true(grepl(sxf, schema$bray$params[[1]]$desc, fixed = TRUE))


  # 4. Every function's probe call (schema_probes.r) runs, and returns what
  # FN_RETURNS says: its class, its kinds, and plots among those listed.

  source('schema_probes.r', local = TRUE)
  fx <- schema_fixtures()
  expect_identical(sort(names(SCHEMA_PROBES)), sort(setdiff(exps, routers)))

  grDevices::pdf(NULL)
  results <- list()
  for (fn in names(SCHEMA_PROBES)) {
    r <- tryCatch(suppressWarnings(eval(SCHEMA_PROBES[[fn]], fx)), error = function (e) e)
    expect_false(inherits(r, 'error'), info = paste(fn, if (inherits(r, 'error')) conditionMessage(r)))
    if (inherits(r, 'error')) next
    results[[fn]] <- r
    ret <- schema[[fn]]$returns
    # A plain matrix's class is 'matrix' alone before R 4.0.
    cls <- ret$class
    if (identical(cls, c('matrix', 'array'))) cls <- class(matrix(0))
    expect_identical(class(r), cls, info = fn)
    expect_identical(mieco_kind(r), as.character(ret$kind), info = fn)
    if (isTRUE(ret$plots_depend)) expect_true(all(mieco_plots(r) %in% ret[['plots']]), info = fn)
    else                          expect_identical(mieco_plots(r), as.character(ret[['plots']]), info = fn)
    expect_identical(isTRUE(ret$figure), startsWith(fn, 'plot_'), info = fn)
  }
  for (fn in routers) expect_identical(schema[[fn]]$returns, list(figure = TRUE), info = fn)

  # The result that each kind's plot is checked with: the first probe
  # result drawn as that kind that has the plot, else SCHEMA_PLOT_PROBES.
  drawn_as <- function (r) intersect(mieco_kind(r), kinds)[1L]
  extra    <- lapply(SCHEMA_PLOT_PROBES, function (cl) suppressWarnings(eval(cl, fx)))
  plot_x   <- function (k, p) {
    for (r in c(results, extra))
      if (identical(drawn_as(r), k) && p %in% mieco_plots(r)) return (r)
    NULL
  }


  # 5. Choices and limits, against the functions: each listed choice runs,
  # an unlisted value fails, and so do values just outside each limit.
  # SCHEMA_PROBE_SKIP lists the checks a probe can't make, with the reason.

  run <- function (cl) tryCatch({ suppressWarnings(eval(cl, fx)); NULL }, error = function (e) conditionMessage(e))

  check_choices <- function (cl, params, key_of, rules_of = NULL) {
    for (p in params) {

      if (isTRUE(p$r_only) || p$name == '...') next
      # Only fixed choices and numbers have values to check.
      if (!(p$type == 'choice' && is.null(p$from)) && !p$type %in% c('integer', 'number')) next
      keys <- key_of(p$name)
      skip <- unlist(SCHEMA_PROBE_SKIP[keys])
      key  <- keys[[length(keys)]]
      if ('all' %in% skip) next

      # An argument that has an effect only `when` others are set is
      # checked with them set: `is` to its first value. One that needs
      # another argument given (`not_null`) is left to the function's own
      # tests.
      pcl <- cl
      if (length(p$when)) {
        if (any(vapply(p$when, function (w) isTRUE(w$not_null), logical(1)))) next
        # A `when` that never holds (`is` none: the `pseudocount` of a metric
        # that refuses every norm that takes logs) leaves nothing to check.
        if (any(vapply(p$when, function (w) !is.null(w[['is']]) && !length(w[['is']]), logical(1)))) next
        for (w in p$when) {
          if (!is.null(w$any)) w <- w$any[[1L]]   # any one will do: the first
          # `is_null` and `not` come from rules turned round (another
          # argument not given, or not some value): the probe's value is
          # left as it is, unless it is given.
          if (!is.null(w[['is']])) pcl[w$param] <- list(w[['is']][[1L]])
          else if (isTRUE(w$is_null) && w$param %in% names(pcl)) pcl[[w$param]] <- NULL
        }
        if (!is.null(rules_of)) pcl <- schema_rules_keep(rules_of, pcl, p$name, schema[[rules_of]], fx)
        e <- run(pcl)
        expect_null(e, info = paste0(key, ': the probe fails with its `when` set: ', e))
        if (!is.null(e)) next
      }

      # Probes have their samples in rows.
      if (p$name == 'margin') skip <- c(skip, '"2"')

      # (The value given, with the function's rules kept: FN_RULES, below.)
      set  <- function (v) {
        c2 <- pcl
        c2[p$name] <- list(v)
        if (!is.null(rules_of)) c2 <- schema_rules_keep(rules_of, c2, p$name, schema[[rules_of]], fx)
        c2
      }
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

  for (fn in setdiff(fns, routers)) {
    cl <- SCHEMA_PROBES[[fn]]
    if (identical(cl[[1L]], quote(suppressWarnings))) cl <- cl[[2L]]
    cl <- match.call(get(fn, ns), cl)   # every argument named, so any can be set
    base <- run(cl)
    expect_null(base, info = paste(fn, base))
    if (!is.null(base)) next
    check_choices(cl, schema[[fn]]$params, function (a) paste0(fn, '$', a),
                  rules_of = if (fn %in% names(FN_RULES)) fn)
  }

  # Each kind's arguments under each of its plots, through the plot_*()
  # function. Arguments listed for a plot are read by it: given as an
  # error, they fail the drawing function's call.
  forced <- function (k, p, x, a) {
    d  <- get(paste0('plot_mieco_', k), ns)
    cl <- c(list(d, x), if ('type' %in% names(formals(d))) list(type = p),
            stats::setNames(list(quote(stop('mieco_schema_forced'))), a))
    e  <- tryCatch({ suppressWarnings(suppressMessages(eval(as.call(cl), fx))); '' }, error = function (e) conditionMessage(e))
    grepl('mieco_schema_forced', e, fixed = TRUE)
  }

  for (k in kinds) {
    for (p in kind_plots(k)) {
      key <- paste0(k, ':', p)
      if ('no probe' %in% SCHEMA_PROBE_SKIP[[key]]) next
      x   <- plot_x(k, p)
      if (is.null(x)) {
        expect_true('no probe' %in% SCHEMA_PROBE_SKIP[[key]], info = paste(key, 'has no probe'))
        next
      }
      fn <- paste0('plot_', p)
      fx$.x <- x
      cl <- as.call(list(as.name(fn), quote(.x)))
      base <- run(cl)
      expect_null(base, info = paste(key, base))
      if (!is.null(base)) next
      args <- schema[[fn]]$kinds[[k]]$args
      check_choices(cl, args, function (a) c(paste0('plot_mieco_', k, '$', a), paste0('plot_mieco_', k, ':', p, '$', a)))
      for (a in args) {
        if (isTRUE(a$r_only) || a$name == '...') next
        if ('unread' %in% SCHEMA_PROBE_SKIP[[paste0('plot_mieco_', k, ':', p, '$', a$name)]]) next
        expect_true(forced(k, p, x, a$name), info = paste0(key, '$', a$name, ' is listed but not read'))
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


  # 8. Plot functions, as a program reads them.

  # A plot function's entry: `x`, a result, and `...`, whose arguments
  # depend on the kind of `x`.
  e <- schema$plot_scatter
  expect_identical(vapply(e$params, `[[`, '', 'name'), c('x', '...'))
  expect_identical(e$params[[1]]$type, 'result')
  expect_true(isTRUE(e$params[[1]]$r_only))
  expect_identical(e$params[[2]]$to, 'x')
  expect_identical(e$returns, list(figure = TRUE))
  expect_true(all(c('ord', 'diablo', 'procrustes_test', 'alpha_test', 'cohesion') %in% names(e$kinds)))
  expect_false('dist' %in% names(e$kinds))
  expect_identical(names(e$kinds), plot_kinds_of('scatter'))

  # The kind's arguments for this plot, with their specs and their text from
  # the kind's page (ord_plots, section "Arguments").
  ord <- e$kinds$ord
  expect_identical(ord$page, 'ord_plots')
  expect_true(ord$default)
  expect_identical(ord$plots, c('scatter', 'rank'))
  a <- stats::setNames(ord$args, vapply(ord$args, `[[`, '', 'name'))
  expect_true(all(c('groups', 'data', 'axes', 'ellipses', 'hulls', 'spiders', 'legend', '...') %in% names(a)))
  expect_false(any(c('type', 'x', 'numerator', 'denominator') %in% names(a)))
  expect_identical(a$ellipses$type, 'choice')
  expect_identical(a$ellipses$choices, c('none', 'confidence', 'prediction', 'data', 'data_t', 'sd', 'se', 'ehull'))
  expect_identical(a$ellipses$default, 'none')
  expect_identical(a$groups$type, 'samples')
  expect_true(isTRUE(a$data$r_only))
  expect_true(isTRUE(a[['...']]$r_only))
  expect_true(startsWith(a$groups$desc, 'Colours the samples by group'))
  expect_identical(a$legend$choices, c('right', 'bottom'))
  expect_identical(a$legend$default, 'right')

  # The same kind under another of its plots: only that plot's arguments,
  # and the text written for it.
  r <- schema$plot_rank$kinds$ord
  expect_false(r$default)
  rn <- vapply(r$args, `[[`, '', 'name')
  expect_true(all(c('axes', 'loadings', 'numerator', 'denominator') %in% rn))
  expect_false(any(c('ellipses', 'groups', 'hulls') %in% rn))
  expect_true(grepl('ranked', r$args[[match('axes', rn)]]$desc))

  # A DA kind's forest plot has `n_features`; its volcano plot hasn't.
  expect_true('n_features' %in% vapply(schema$plot_forest$kinds$deseq2$args, `[[`, '', 'name'))
  expect_false('n_features' %in% vapply(schema$plot_volcano$kinds$deseq2$args, `[[`, '', 'name'))
  expect_identical(schema$plot_forest$kinds$deseq2$page, 'deseq2_plots')
  expect_identical(schema$plot_volcano$kinds$da_wilcoxon$page, 'da_ttest_plots')

  # plot_tree() has its own arguments, and draws lefse() results.
  expect_identical(schema$plot_tree$params[[1]]$name, 'tree')
  expect_identical(names(schema$plot_tree$kinds), 'lefse')
  expect_identical(vapply(schema$plot_tree$kinds$lefse$args, `[[`, '', 'name'), c('layout', '...'))
  expect_true(isTRUE(schema$plot_tree$returns$figure))

  # What a function returns: its class, kinds and plots, one function per
  # base type.
  ret <- function (fn) schema[[fn]]$returns[c('class', 'kind', 'plots')]
  expect_identical(ret('pcoa'), list(class = c('mieco', 'matrix', 'array'), kind = 'ord', plots = 'scatter'))
  expect_identical(ret('pca')$plots, c('scatter', 'rank'))
  expect_identical(ret('bray'), list(class = c('mieco', 'dist'), kind = 'dist', plots = 'heatmap'))
  expect_identical(ret('permanova'), list(class = 'mieco', kind = c('permanova', 'test'), plots = 'null'))
  expect_identical(ret('da_ttest'), list(
    class = c('mieco', 'data.frame'), kind = c('da_ttest', 'da', 'features'),
    plots = c('volcano', 'effect', 'ma', 'forest', 'rank') ))
  expect_identical(schema$shannon$returns[c('class', 'kind')], list(class = 'mieco', kind = 'alpha'))
  expect_null(schema$shannon$returns$plots)
  expect_identical(schema$list_metrics$returns, list(class = 'data.frame', as_data_frame = TRUE, predict = FALSE))
  expect_true(schema$random_forest$returns$predict)
  expect_true(schema$shared_features$returns$plots_depend)
  expect_identical(schema$shared_features$returns[['plots']], c('venn', 'upset'))
  # The plots a result can have are drawn by the plot functions that list
  # its kind.
  for (fn in fns) {
    r <- schema[[fn]]$returns
    if (!length(r[['plots']])) next
    k <- intersect(r$kind, kinds)[1L]
    for (p in r[['plots']])
      expect_true(k %in% names(schema[[paste0('plot_', p)]]$kinds), info = paste(fn, p))
  }

  # The S3 methods are not described.
  expect_false(any(startsWith(fns, 'plot.')))
  expect_false(any(startsWith(fns, 'print.')))
  expect_error(mieco_schema('plot.mieco'), class = 'mieco_input_error')
  expect_error(mieco_schema('plot.mieco_ord'), class = 'mieco_input_error')


  # 9. What values each function's count table may hold (`count_values`).
  # Every function that takes one says. A method of a registry says what
  # its row's `input` says (test-method_info.r observes those); a wrapper
  # leaves it to its methods, whose rows say; every other function's is
  # observed again here, as data-raw/fn_count_values.r observed it.

  vocab    <- c('counts', 'proportions', 'abundances', 'absolute')
  observed <- character(0)
  for (fn in fns) {
    e <- schema[[fn]]
    if (is.null(schema_counts_arg(e$params))) {
      expect_null(e$count_values, info = fn)
      next
    }
    expect_identical(length(e$count_values), 1L, info = paste(fn, 'has no count_values'))
    if (!length(e$count_values)) next
    if (identical(e$count_values, 'method')) {
      nms <- vapply(e$params, `[[`, '', 'name')
      sel <- e$params[[match(e$count_values_by, nms)]]
      expect_false(is.null(sel$from), info = fn)
      # (The norm "none", which changes nothing, has no `input`.)
      inputs <- vapply(sel$choices, function (k) if (identical(k$id, 'none')) 'counts' else paste0('', k$input), '')
      expect_true(all(inputs %in% vocab), info = paste(fn, paste(unique(inputs), collapse = ' ')))
      next
    }
    expect_true(e$count_values %in% vocab, info = fn)
    expect_null(e$count_values_by, info = fn)
    m <- method_values()[fn]
    if (!is.na(m)) {
      expect_identical(e$count_values, unname(m), info = fn)
      next
    }
    observed <- c(observed, fn)
    seen <- schema_observe_values(fn, fx, e)
    expect_identical(seen, e$count_values, info = paste0(
      fn, ' now behaves as "', seen, '": run data-raw/fn_count_values.r ',
      'and update FN_COUNT_VALUES' ))
  }
  expect_identical(sort(observed), sort(unlist(FN_COUNT_VALUES, use.names = FALSE)),
                   info = 'FN_COUNT_VALUES lists the functions observed, and no others')

  expect_identical(schema$rarefaction_curve$count_values, 'counts')
  expect_identical(schema$alpha_div$count_values, 'method')
  expect_identical(schema$alpha_div$count_values_by, 'metric')
  expect_identical(schema$da_sensitivity$count_values_by, 'test')
  expect_identical(schema$deseq2$count_values, 'counts')
  expect_identical(schema$shannon$count_values, 'proportions')
  expect_null(schema$pcoa$count_values)


  # 10. The rules between arguments (FN_RULES), against the functions: in
  # each function's probe call, with the rule's conditions met and the rule
  # kept, the function runs; each way of breaking the rule makes it fail.
  # mieco_check() fails too, given the arguments that aren't R-only, where
  # the rule names none that are.

  cond_params <- function (r) unique(c(
    vapply(r$when, `[[`, '', 'param'),
    unlist(lapply(c(as.list(r$one_of), as.list(r$any_of), as.list(r$requires), as.list(r$forbids)),
                  function (x) if (is.list(x)) x$param else x)) ))

  grDevices::pdf(NULL)
  for (fn in names(FN_RULES)) {
    e  <- schema[[fn]]
    expect_identical(e$rules, c(FN_RULES[[fn]], DATA_RULES[[fn]]), info = fn)
    cl <- SCHEMA_PROBES[[fn]]
    if (identical(cl[[1L]], quote(suppressWarnings))) cl <- cl[[2L]]
    cl <- match.call(get(fn, ns), cl)
    specs  <- stats::setNames(e$params, vapply(e$params, `[[`, '', 'name'))
    data_of <- function (b) if (!is.null(b$data)) eval(b$data, fx) else fx$meta
    as_args <- function (b) {
      a <- as.list(b)[-1L]
      # What a web form gives: named, and not R-only (`cpus` and `data` may
      # go through `...`).
      a <- a[nzchar(names(a)) & !names(a) %in% c('cpus', 'data')]
      a <- a[!vapply(names(a), function (nm) isTRUE(specs[[nm]]$r_only), logical(1))]
      lapply(a, function (v) if (inherits(v, 'formula') || (is.call(v) && identical(v[[1L]], quote(`~`)))) paste(deparse(v), collapse = ' ') else eval(v, fx))
    }

    for (i in seq_along(FN_RULES[[fn]])) {
      r    <- FN_RULES[[fn]][[i]]
      info <- paste0(fn, ' rule ', i)
      expect_true(all(cond_params(r) %in% names(specs)), info = info)
      rc   <- schema_rule_calls(fn, i, cl, e, fx)
      base <- run(rc$base)
      expect_null(base, info = paste(info, 'kept:', base))
      checkable <- !any(vapply(cond_params(r), function (nm) isTRUE(specs[[nm]]$r_only), logical(1)))
      for (how in names(rc$breaks)) {
        expect_false(is.null(run(rc$breaks[[how]])), info = paste(info, 'accepts the call', how))
        if (checkable)
          expect_error(mieco_check(fn, as_args(rc$breaks[[how]]), data_of(rc$breaks[[how]])), class = 'mieco_input_error',
                       info = paste(info, how))
      }
      if (checkable)
        expect_silent(mieco_check(fn, as_args(rc$base), data_of(rc$base)), info = paste(info, 'kept'))
    }
  }

  grDevices::dev.off()

  # The messages.
  expect_error(mieco_check('rarefy', list(depth = 10, coverage = 0.9)),
               '`coverage` can\'t be given when `depth` is given', class = 'mieco_input_error')
  expect_error(mieco_check('deseq2', list(groups = 'g', alternative = 'equivalence')),
               '`lfc_threshold` must be greater than 0 when `alternative` is "equivalence"')
  expect_error(mieco_check('maaslin3', list(groups = 'g', norm = 'rclr')),
               '`norm` can\'t be "rclr" when `warn_prevalence` is TRUE')
  expect_error(mieco_check('permanova', list()), 'Give exactly one of: `groups`, `formula`')
  expect_error(mieco_check('alpha_lm', list(groups = 'g', alternative = 'less')),
               'Give at least one of: `by` is "onedf", `pairwise` is TRUE, `at`, `trend` when `alternative` is not "two.sided"')
  expect_silent(mieco_check('alpha_lm', list(groups = 'g', alternative = 'less', by = 'onedf')))
  # A rule on an R-only argument is left to the function.
  expect_silent(mieco_check('mpd', list()))

#})
