# (Validation tier. The build tier's tests/full/build/test-phylo_signal.r has the rest.)

#test_that("phylo_signal", {

  ex   <- readRDS('../expected/phylo_signal.rds')
  tr   <- structure(ex$tree, class = 'phylo')
  cm   <- ex$counts
  meta <- ex$meta
  used <- setdiff(colnames(cm), 'otu7')


  # The result. ====


  pdf(NULL)
  dev.off()


  # cpus. ====



  # ---- validation ----

  # Same classes, statistics and p-values as vegan::mantel.correlog() on
  # ape::cophenetic.phylo() and the optima by hand, given the same
  # permutations: stored results.

  for (cs in ex$cases) {

    a    <- cs$args
    info <- paste(c(cs$vars, deparse(a)), collapse = ' ')
    args <- list(
      cm, meta, reformulate(cs$vars), tr, scale = cs$scale,
      method       = if (is.null(a$r.type)) 'pearson' else a$r.type,
      p_adjust     = if (is.null(a$mult)) 'holm' else a$mult,
      progressive  = if (is.null(a$progressive)) TRUE else a$progressive,
      permutations = ex$perms,
      cpus         = 1 )
    if (!is.null(a$break.pts)) args$breaks <- a$break.pts else args$n_classes <- a$n.class

    expect_message(res <- do.call(phylo_signal, args), 'otu7')

    expect_equal(attr(res, 'breaks')[-1], cs$breaks[-1], tolerance = 1e-14, info = info)
    expect_equal(res$class_mid[-1], cs$class_mid[-1], tolerance = 1e-12, info = info)
    expect_identical(2L * res$n_pairs, as.integer(cs$n_dist), info = info)
    expect_identical(is.na(res$r), is.na(cs$r), info = info)
    expect_equal(res$r, cs$r, tolerance = 1e-12, info = info)
    expect_identical(res$p_value, cs$p_value, info = info)
    # vegan leaves the adjusted p-values of the classes after an untested
    # one between tested ones NA (see ?mantel_correlogram); the others
    # match exactly.
    ok <- !is.na(cs$p_adjusted)
    expect_identical(res$p_adjusted[ok], cs$p_adjusted[ok], info = info)

    # taxa_dm from ape::cophenetic.phylo() gives the same.
    dm_args <- args
    dm_args[[4]] <- NULL
    dm_args$taxa_dm <- structure(ex$cophenetic, Size = length(used), Labels = used, class = 'dist')
    expect_message(rd <- do.call(phylo_signal, dm_args), 'otu7')
    expect_equal(rd$r, res$r, tolerance = 1e-12, info = info)
    expect_identical(rd$p_value, res$p_value, info = info)
  }

#})
