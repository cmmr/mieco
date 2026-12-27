#test_that("what the schema says the functions need of the data is what they need", {

  # Each method of each wrapper, and each other function atima's pages
  # call, on datasets that each fail one need (schema_needs.r): a run that
  # fails although mieco_resolve() found no problem is a need missing from
  # the schema (FN_NEEDS, DATA_RULES, a registry's columns); a run that
  # works although it found one, a need declared that the function doesn't
  # have (unless NEEDS_LENIENT says why it stands). data-raw/schema_needs.r
  # prints the same table.

  source('../schema_needs.r', local = TRUE)
  tab <- needs_table()
  expect_true(nrow(tab) > 1000L)
  bad <- tab[!tab$agree, ]
  for (i in seq_len(nrow(bad)))
    expect_true(FALSE, info = sprintf(
      '%s(%s) on %s (%s): mieco_resolve() says %s; the run %s', bad$fn[[i]], bad$method[[i]],
      bad$variant[[i]], NEEDS_VARIANTS[[bad$variant[[i]]]],
      if (is.na(bad$resolve[[i]])) 'nothing' else paste0('"', bad$resolve[[i]], '"'),
      if (is.na(bad$error[[i]])) 'works' else paste0('fails: "', bad$error[[i]], '"') ))
  # The known cases.
  key <- paste0(tab$fn, '(', tab$method, ')@', tab$variant)
  refused <- function (k) !is.na(tab$resolve[match(k, key)])
  for (k in c('alpha_test(alpha_wilcoxon)@grp6', 'alpha_test(alpha_ttest)@grp6', 'da_test(edger_exact)@grp6',
              'da_test(metagenomeseq)@grp6', 'count_ord(oplsda)@grp6', 'alpha_power(grp)@grp6',
              'coda_lasso(grp)@grp6', 'alpha_test(alpha_cor)@base', 'count_ord(lda)@wide',
              'beta_div(mahalanobis_distance)@wide', 'dist_test(mirkat)@grp6', 'plot_ternary(grp)@base',
              'first_differences(x)@grp_na', 'neutral_model(grp)@grp_one',
              'da_test(deseq2)@props', 'alpha_div(faith)@no_tree', 'count_ord(dpcoa)@no_tree',
              'alpha_power(alpha_kruskal)@grp_one'))
    expect_true(refused(k), info = k)
  for (k in c('alpha_test(alpha_kruskal)@grp6', 'da_test(linda)@grp6', 'alpha_test(alpha_cor)@grp_num',
              'count_ord(lda)@base', 'alpha_div(shannon)@props', 'assembly_processes(grp)@grp_na',
              'volatility(x)@grp_na', 'feature_volatility(subj)@grp_na', 'envfit()@grp_na'))
    expect_false(refused(k), info = k)


  # The ordination plots' arguments that only some methods' results use
  # (schema_source_env()$PLOT_ARG_METHODS): those whose results hold what each draws.
  d <- needs_data('base')
  for (w in c('dist_ord', 'count_ord')) {
    df <- list_methods(w)
    for (ch in lapply(seq_len(nrow(df)), function (i) as.list(df[i, ]))) {
      args <- list(if (w == 'dist_ord') bray(d$counts) else d$counts, ch$id, cpus = 1L)
      if (ch$design != 'none') args <- c(args, list(groups = 'grp', data = d$meta))
      if (isTRUE(ch$tree)) args$tree <- d$tree
      x <- suppressWarnings(do.call(w, args))
      has <- function (a) !is.null(attr(x, a)) && NROW(attr(x, a)) > 0L
      expect_identical(has('biplot'), ch$id %in% schema_source_env()$PLOT_ARG_METHODS$ord$biplot, info = paste(ch$id, 'biplot'))
      expect_identical(has('centroids'), ch$id %in% schema_source_env()$PLOT_ARG_METHODS$ord$centroids, info = paste(ch$id, 'centroids'))
      expect_identical(has('target'), ch$id %in% schema_source_env()$PLOT_ARG_METHODS$ord$target, info = paste(ch$id, 'target'))
      expect_identical(as.character(attr(x, 'method')) %in% ORD_PCA_FAMILY, ch$id %in% schema_source_env()$PLOT_ARG_METHODS$ord$links,
                       info = paste(ch$id, 'links'))
      fits <- !inherits(try(suppressWarnings(ord_biplot(x, d$counts, cpus = 1L)), silent = TRUE), 'try-error')
      expect_identical(fits, ch$id %in% schema_source_env()$PLOT_ARG_METHODS$ord$arrows, info = paste(ch$id, 'arrows'))
      # (Of one axis, a strip chart, the core has nothing to scale.)
      takes <- if (ncol(x) > 1L) !inherits(try(core_figure(x, 'scatter', list(scaling = 'form'), list(width = 7, height = 7)), silent = TRUE), 'try-error')
               else as.character(attr(x, 'method')) %in% c(ORD_PCA_FAMILY, ORD_VEGAN_FAMILY)
      expect_identical(takes, ch$id %in% schema_source_env()$PLOT_ARG_METHODS$ord$scaling, info = paste(ch$id, 'scaling'))
    }
  }

#})


#------------------------------------------------------------------------------
# What a level of a `split` must hold (SPLIT_LEAST, SPLIT_ONE_GROUP), which
# mieco_resolve() says before the run: no function gives a result for fewer
# samples, or for one group, than they say, called as favourably as it can be;
# and each does with those, or not many more.
#------------------------------------------------------------------------------
local({
  set.seed(3)
  N  <- 24L
  tr <- read_tree('((((F1:1,F2:1):1,(F3:1,F4:1):1):1,F5:2):1,((F6:1,F7:2):1,(F8:1,(F9:1,F10:1):1):1):1);')
  C  <- matrix(stats::rpois(N * 10, rep(c(140, 60, 40, 30, 20, 15, 12, 9, 5, 3), each = N)), N, 10, dimnames = list(paste0('S', 1:N), paste0('F', 1:10)))
  C[cbind(1:N, rep(c(9, 10, 8), 8))] <- 0L
  M  <- data.frame(
    row.names = rownames(C), g = rep(c('a', 'b'), N / 2), x = stats::rnorm(N), w = stats::rnorm(N), subj = paste0('p', rep(1:(N / 2), each = 2)),
    day = rep(1:2, N / 2), src = rep(c('p', NA), N / 2), stringsAsFactors = FALSE )
  V  <- shannon(C) + M$x / 3
  # The arguments that a function needs, or runs faster with, beside its
  # input, `groups = "g"` and `data`.
  more <- list(
    alpha_cor = list(groups = 'x'), alpha_clme = list(groups = 'day'), mirkat = list(groups = 'x'), mantel = list(y = 'x'),
    mantel_partial = list(y = 'x', given = 'w'), coinertia = list(y = c('x', 'w')), mantel_correlogram = list(y = 'x'),
    procrustes_test = list(quote(canberra(counts))), procrustes = list(quote(canberra(counts))),
    distance_decay = list(space = 'x', n_draws = 9), phylo_signal = list(formula = ~ x), sourcetracker = list(sources = 'src', depth = 50, n_draws = 2),
    feast = list(sources = 'src'), dysbiosis_score = list(control = 'a'), first_differences = list(subjects = 'subj', states = 'day'),
    first_distances = list(subjects = 'subj', states = 'day'), volatility = list(subjects = 'subj', states = 'day'), random_forest = list(y = 'g', n_trees = 5, n_folds = 2),
    hill_extrapolation = list(incidence = TRUE, q = 0), permanova_power = list(sizes = c(2, 3), n_draws = 5, permutations = 19, alpha = 0.1),
    alpha_power = list(sizes = c(3, 5)), icamp = list(min_bin_size = 3), capda = list(n_pcoa_axes = 1), corncob = list(phi_formula = ~ 1),
    lefse = list(boot_fraction = 1) )
  runs <- function (f, k, one = FALSE) {
    spec <- SPLIT_FNS[[f]]
    m    <- M[1:k, ]
    if (one) { m$g <- 'a'; m$x <- 1; if (f == 'alpha_clme') m$day <- 1 }
    e    <- list2env(list(counts = C[1:k, , drop = FALSE], x = V[1:k], data = m, tree = tr))
    e$dm <- if (k > 1) bray(e$counts) else structure(numeric(0), Size = 1L, Labels = 'S1', class = 'dist')
    e$ord <- e$dm
    fm   <- names(formals(f))
    a    <- c(list(as.name(if (is.character(spec$input)) spec$input else if ('counts' %in% fm) 'counts' else 'x')), more[[f]])
    # (Where groups are optional, none are the most favourable.)
    if ('groups' %in% spec$vars && is.null(a$groups) && (one || !f %in% SPLIT_ONE_GROUP || f == 'dysbiosis_score')) a$groups <- 'g'
    if ('data' %in% fm) a$data <- quote(data)
    if ('tree' %in% fm) a$tree <- quote(tree)
    for (nm in intersect(c('permutations', 'n_bootstraps', 'n_draws'), fm)) if (is.null(a[[nm]])) a[[nm]] <- 9
    r <- NULL
    utils::capture.output(r <- tryCatch(suppressWarnings(suppressMessages(do.call(f, a, envir = e))), error = identity))
    if (inherits(r, 'error')) return (conditionMessage(r))
    if (spec$main == 'test' && !is.null(u <- split_untestable(list(fit = r))$error)) return (conditionMessage(u))
    if (!is.null(spec$refuse) && !is.null(w <- get(spec$refuse)(r))) return (w)
    if (isTRUE(spec$empty) && is.data.frame(r) && !nrow(r)) return ('empty')
    TRUE
  }
  expect_true(all(c(names(SPLIT_LEAST), SPLIT_ONE_GROUP) %in% c(names(SPLIT_FNS), names(SPLIT_DRAWERS))))
  for (f in names(SPLIT_FNS)) {
    if (isTRUE(SPLIT_FNS[[f]]$follows)) next
    least <- if (f %in% names(SPLIT_LEAST)) SPLIT_LEAST[[f]] else 2L
    for (k in seq_len(least - 1L)) expect_false(isTRUE(runs(f, k)), info = paste(f, k))
    ok <- lapply(least:12, function (k) runs(f, k))
    expect_true(any(vapply(ok, isTRUE, NA)), info = paste(f, ':', ok[[length(ok)]]))
    # (Exactly those, but where what is needed depends on the settings.)
    if (!f %in% c('capda', 'pacmap', 'lda', 'random_forest', 'permanova_power', 'lefse')) expect_true(isTRUE(ok[[1L]]), info = paste(f, least, ok[[1L]]))
    if (length(intersect(c('groups', 'y'), SPLIT_FNS[[f]]$vars)) && !f %in% c('coinertia', 'permanova_power'))
      expect_identical(isTRUE(runs(f, 24L, one = TRUE)), f %in% SPLIT_ONE_GROUP, info = paste(f, 'one group'))
  }
})
