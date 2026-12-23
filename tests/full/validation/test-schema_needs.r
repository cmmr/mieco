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
  # (PLOT_ARG_METHODS): those whose results hold what each draws.
  d <- needs_data('base')
  for (w in c('dist_ord', 'count_ord')) {
    df <- list_methods(w)
    for (ch in lapply(seq_len(nrow(df)), function (i) as.list(df[i, ]))) {
      args <- list(if (w == 'dist_ord') bray(d$counts) else d$counts, ch$id, cpus = 1L)
      if (ch$design != 'none') args <- c(args, list(groups = 'grp', data = d$meta))
      if (isTRUE(ch$tree)) args$tree <- d$tree
      x <- suppressWarnings(do.call(w, args))
      has <- function (a) !is.null(attr(x, a)) && NROW(attr(x, a)) > 0L
      expect_identical(has('biplot'), ch$id %in% PLOT_ARG_METHODS$ord$biplot, info = paste(ch$id, 'biplot'))
      expect_identical(has('centroids'), ch$id %in% PLOT_ARG_METHODS$ord$centroids, info = paste(ch$id, 'centroids'))
      expect_identical(has('target'), ch$id %in% PLOT_ARG_METHODS$ord$target, info = paste(ch$id, 'target'))
      expect_identical(as.character(attr(x, 'method')) %in% ORD_PCA_FAMILY, ch$id %in% PLOT_ARG_METHODS$ord$links,
                       info = paste(ch$id, 'links'))
      fits <- !inherits(try(suppressWarnings(ord_biplot(x, d$counts, cpus = 1L)), silent = TRUE), 'try-error')
      expect_identical(fits, ch$id %in% PLOT_ARG_METHODS$ord$arrows, info = paste(ch$id, 'arrows'))
      takes <- !inherits(try(ord_plot_scaling(x, seq_len(min(2L, ncol(x))), 'form'), silent = TRUE), 'try-error')
      expect_identical(takes, ch$id %in% PLOT_ARG_METHODS$ord$scaling, info = paste(ch$id, 'scaling'))
    }
  }

#})
