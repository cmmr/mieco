# (Validation tier. The build tier's tests/full/build/test-phylo_signal.r has the rest.)

#test_that("phylo_signal", {

  ex   <- readRDS('../expected/phylo_signal.rds')
  tr   <- structure(ex$tree, class = 'phylo')
  cm   <- ex$counts
  meta <- ex$meta
  used <- setdiff(colnames(cm), 'otu7')
  small <- matrix(
    c(9, 8, 1, 0, 0, 0,
      7, 9, 2, 1, 0, 0,
      1, 2, 9, 8, 1, 0,
      0, 1, 7, 9, 2, 1,
      0, 0, 1, 2, 9, 8,
      0, 0, 0, 1, 8, 9 ), 6, 6, byrow = TRUE,
    dimnames = list(paste0('S', 1:6), LETTERS[1:6]) )
  site <- data.frame(row.names = paste0('S', 1:6), pH = c(4, 4.5, 6, 6.5, 8, 8.5), t = c(1, 3, 2, 5, 4, 6))


  # The result. ====


  pdf(NULL)
  dev.off()


  # Arguments: formulas, data from an object, taxa_dm, scale. ====


  # A taxon absent from every sample is left out, with a message; a tree
  # with tips that aren't taxa.
  s0 <- cbind(small, G = 0)
  # ... and with unnamed taxa_dm over all the taxa.
  tdm <- as.dist(as.matrix(cophenetic_by_hand <- dist(c(1, 2, 4, 7, 11, 16, 22))))
  expect_message(rt <- phylo_signal(unname(s0), site, ~ pH, taxa_dm = tdm, n_classes = 3, permutations = 0, cpus = 1))
  expect_identical(attr(rt, 'dropped'), '7')


  # cpus. ====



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

  # The optima by hand, and the patristic distances of ape's cophenetic().
  res <- suppressMessages(phylo_signal(cm, meta, ~ pH + temp + moisture, tr, permutations = 0, cpus = 1))
  expect_equal(attr(res, 'optima'), ex$optima, tolerance = 1e-13)
  pd_tree <- mieco:::ps_phylo_dist(tr, NULL, colnames(cm), ncol(cm), colnames(cm) %in% used, 1L)
  expect_equal(pd_tree, ex$cophenetic, tolerance = 1e-13)

  # iCAMP's dniche(method = 'niche.value', overalldist = TRUE) on a table
  # whose samples have equal totals: its overall niche differences.
  env <- as.matrix(meta[c('pH', 'temp', 'moisture')])
  nd  <- mieco:::ps_niche_dist(attr(res, 'optima'), apply(env, 2, sd))
  expect_equal(nd, ex$icamp_nd, tolerance = 1e-12)

  # Identical for any number of threads, with more taxa.
  set.seed(5)
  newick <- function (tips) {
    if (length(tips) == 1) return (tips)
    h <- length(tips) %/% 2
    sprintf('(%s:%.3f,%s:%.3f)', newick(tips[1:h]), runif(1), newick(tips[-(1:h)]), runif(1))
  }
  bt  <- read_tree(paste0(newick(paste0('t', 1:300)), ';'))
  bm  <- matrix(rpois(60 * 300, 2), 60, 300, dimnames = list(paste0('S', 1:60), paste0('t', 1:300)))
  env <- data.frame(row.names = rownames(bm), a = rnorm(60), b = runif(60))
  rr  <- lapply(c(1, 2, 4), function (k) phylo_signal(bm, env, tree = bt, permutations = 49, cpus = k))
  expect_identical(rr[[1]], rr[[2]])
  expect_identical(rr[[1]], rr[[3]])
  pd1 <- mieco:::ps_phylo_dist(bt, NULL, colnames(bm), 300L, rep(TRUE, 300), 1L)
  pd4 <- mieco:::ps_phylo_dist(bt, NULL, colnames(bm), 300L, rep(TRUE, 300), 4L)
  expect_identical(pd1, pd4)

#})
