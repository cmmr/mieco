# (Build tier. The validation tier's tests/full/validation/test-phylo_signal.r has the rest.)

#test_that("phylo_signal", {

  ex   <- readRDS('../expected/phylo_signal.rds')
  tr   <- structure(ex$tree, class = 'phylo')
  cm   <- ex$counts
  meta <- ex$meta
  used <- setdiff(colnames(cm), 'otu7')

  # A small table, a tree, and a variable that tracks a clade.
  small_tree <- read_tree('((A:1,B:1):2,((C:1,D:2):1,(E:0.5,F:1.5):2):1);')
  small <- matrix(
    c(9, 8, 1, 0, 0, 0,
      7, 9, 2, 1, 0, 0,
      1, 2, 9, 8, 1, 0,
      0, 1, 7, 9, 2, 1,
      0, 0, 1, 2, 9, 8,
      0, 0, 0, 1, 8, 9 ), 6, 6, byrow = TRUE,
    dimnames = list(paste0('S', 1:6), LETTERS[1:6]) )
  site <- data.frame(row.names = paste0('S', 1:6), pH = c(4, 4.5, 6, 6.5, 8, 8.5), t = c(1, 3, 2, 5, 4, 6))



  # Regression: stored values on the small table. ====

  # vegan::mantel.correlog() on ape::cophenetic.phylo() gives these
  # statistics (and with the same permutations, the same p-values).
  res <- phylo_signal(small, site, ~ pH, small_tree, n_classes = 3, permutations = 99, cpus = 1)
  expect_equal(attr(res, 'breaks'), c(2, 23 / 6, 34 / 6, 7.5), tolerance = 1e-14)
  expect_identical(res$n_pairs, c(3L, 3L, 9L))
  expect_equal(res$r, c(0.732213860074645, NA, -0.642428366834282), tolerance = 1e-12)

  # The optima by hand: relative abundances weight each sample.
  a   <- small / rowSums(small)
  opt <- crossprod(a, as.matrix(site)) / colSums(a)
  r2  <- phylo_signal(small, site, tree = small_tree, n_classes = 3, permutations = 0, cpus = 1)
  expect_equal(attr(r2, 'optima'), opt, tolerance = 1e-14)
  expect_identical(attr(r2, 'variables'), c('pH', 't'))
  expect_identical(attr(r2, 'dropped'), character(0))
  # Counts or proportions: the same optima.
  r3 <- phylo_signal(a * 7, site, tree = small_tree, n_classes = 3, permutations = 0, cpus = 1)
  expect_equal(attr(r3, 'optima'), opt, tolerance = 1e-14)
  expect_equal(r3$r, r2$r, tolerance = 1e-12)



  # The result. ====

  expect_identical(class(res), c('mieco', 'data.frame'))
  expect_identical(attr(res, '.mieco')$kind, c('phylo_signal', 'mantel_correlogram'))
  expect_identical(attr(res, '.mieco')$fn, 'phylo_signal')
  expect_identical(attr(res, '.mieco')$plots, 'correlogram')
  expect_identical(attr(res, '.mieco')$title, 'Phylogenetic Signal in Niche Preferences')
  expect_identical(names(res), c(
    'class_from', 'class_to', 'class_mid', 'n_pairs', 'r', 'p_value', 'p_adjusted' ))
  expect_identical(attr(res, 'n_perm'), 99L)
  expect_true(attr(res, 'scale'))
  expect_identical(dim(attr(res, 'r_perm')), c(3L, 99L))

  expect_identical(result_parts(res), c('classes', 'optima'))
  df <- as.data.frame(res)
  expect_identical(class(df), 'data.frame')
  expect_identical(names(df), names(res))
  od <- as.data.frame(res, part = 'optima')
  expect_identical(od$feature, LETTERS[1:6])
  expect_equal(od$pH, unname(opt[, 'pH']), tolerance = 1e-14)

  out <- capture.output(print(res))
  expect_true(any(grepl('Phylogenetic signal', out)))
  expect_true(any(grepl('Phylogenetic signal', methods_text(res))))

  pdf(NULL)
  expect_identical(plot(res), res)
  expect_identical(plot_correlogram(res, alpha = 0.1, xlab = 'Distance'), res)
  dev.off()



  # Arguments: formulas, data from an object, taxa_dm, scale. ====

  # The formula as text, and the columns as the default.
  expect_identical(
    no_mieco(phylo_signal(small, site, 'pH', small_tree, n_classes = 3, permutations = 9, cpus = 1)),
    no_mieco(phylo_signal(small, site, ~ pH, small_tree, n_classes = 3, permutations = 9, cpus = 1)) )
  expect_identical(
    no_mieco(phylo_signal(small, site, tree = small_tree, n_classes = 3, permutations = 9, cpus = 1)),
    no_mieco(phylo_signal(small, site, ~ pH + t, small_tree, n_classes = 3, permutations = 9, cpus = 1)) )

  # A non-numeric column is ignored without a formula.
  site2 <- cbind(site, kind = letters[1:6])
  expect_identical(
    no_mieco(phylo_signal(small, site2, tree = small_tree, n_classes = 3, permutations = 9, cpus = 1)),
    no_mieco(phylo_signal(small, site, tree = small_tree, n_classes = 3, permutations = 9, cpus = 1)) )

  # Distances among the taxa instead of the tree (no names: in order).
  pd <- as.dist(matrix(c(
    0, 2, 6, 7, 6.5, 7.5,
    2, 0, 6, 7, 6.5, 7.5,
    6, 6, 0, 3, 4.5, 5.5,
    7, 7, 3, 0, 5.5, 6.5,
    6.5, 6.5, 4.5, 5.5, 0, 2,
    7.5, 7.5, 5.5, 6.5, 2, 0 ), 6, 6, dimnames = list(LETTERS[1:6], LETTERS[1:6])))
  rd <- phylo_signal(small, site, ~ pH, taxa_dm = pd, n_classes = 3, permutations = 99, cpus = 1)
  expect_equal(no_mieco(rd), no_mieco(res), tolerance = 1e-14)
  sm <- as.matrix(site)
  rownames(sm) <- NULL
  rd2 <- phylo_signal(unname(small), sm, ~ pH, taxa_dm = unname(as.matrix(pd)),
                      n_classes = 3, permutations = 99, cpus = 1)
  expect_equal(rd2$r, res$r, tolerance = 1e-14)
  expect_identical(rownames(attr(rd2, 'optima')), as.character(1:6))

  # Taxa as columns or rows.
  expect_identical(
    no_mieco(phylo_signal(t(small), site, ~ pH, small_tree, margin = 2, n_classes = 3, permutations = 9, cpus = 1)),
    no_mieco(phylo_signal(small, site, ~ pH, small_tree, n_classes = 3, permutations = 9, cpus = 1)) )

  # scale changes nothing with one variable, and something with two.
  r_ns <- phylo_signal(small, site, ~ pH, small_tree, scale = FALSE, n_classes = 3, permutations = 99, cpus = 1)
  expect_equal(r_ns$r, res$r, tolerance = 1e-12)
  r_s2 <- phylo_signal(small, site, ~ pH + t, small_tree, n_classes = 3, permutations = 0, cpus = 1)
  r_n2 <- phylo_signal(small, site, ~ pH + t, small_tree, scale = FALSE, n_classes = 3, permutations = 0, cpus = 1)
  expect_false(isTRUE(all.equal(r_s2$r, r_n2$r)))
  expect_false(attr(r_n2, 'scale'))

  # Sturges' rule, said; breaks.
  expect_message(rs <- phylo_signal(small, site, ~ pH, small_tree, n_classes = 'auto', permutations = 0, cpus = 1),
                 "Sturges' rule for 15 pairs of taxa")
  expect_identical(nrow(rs), 5L)
  rb <- phylo_signal(small, site, ~ pH, small_tree, breaks = c(0, 3, 6, 9), permutations = 0, cpus = 1)
  expect_identical(attr(rb, 'breaks'), c(0, 3, 6, 9))

  # A taxon absent from every sample is left out, with a message; a tree
  # with tips that aren't taxa.
  s0 <- cbind(small, G = 0)
  big_tree <- read_tree('(((A:1,B:1):2,((C:1,D:2):1,(E:0.5,F:1.5):2):1):1,(G:1,H:2):3);')
  expect_message(r0 <- phylo_signal(s0, site, ~ pH, big_tree, n_classes = 3, permutations = 99, cpus = 1),
                 'Left out 1 taxon absent from every sample: G')
  expect_equal(no_mieco(r0)[names(r0)], no_mieco(res)[names(res)], tolerance = 1e-14)
  expect_identical(attr(r0, 'dropped'), 'G')
  expect_message(phylo_signal(cbind(s0, H = 0, I = 0, J = 0, K = 0, L = 0), site, ~ pH, taxa_dm = dist(1:12),
                              n_classes = 3, permutations = 0, cpus = 1),
                 '6 taxa.*G, H, I, J, K, and 1 more')
  # ... and with unnamed taxa_dm over all the taxa.
  tdm <- as.dist(as.matrix(cophenetic_by_hand <- dist(c(1, 2, 4, 7, 11, 16, 22))))
  expect_message(rt <- phylo_signal(unname(s0), site, ~ pH, taxa_dm = tdm, n_classes = 3, permutations = 0, cpus = 1))
  expect_identical(attr(rt, 'dropped'), '7')

  # Ties among the phylogenetic distances (2 pairs at 2, 5 at 4, 8 at 6):
  # pairs on a boundary fall in the class below it.
  eq_tree <- read_tree('(((A:1,B:1):1,(C:1,D:1):1):1,(E:2,F:2):1);')
  re <- phylo_signal(small, site, ~ pH, eq_tree, breaks = c(2, 4, 6), permutations = 0, cpus = 1)
  expect_identical(re$n_pairs, c(7L, 8L))

  # Missing values in a variable: those samples are left out.
  sna <- site
  sna$pH[[2]] <- NA
  expect_warning(rna <- phylo_signal(small, sna, ~ pH, small_tree, n_classes = 3, permutations = 0, cpus = 1),
                 class = 'mieco_na_dropped')
  expect_equal(
    attr(rna, 'optima'),
    attr(phylo_signal(small[-2, ], site[-2, ], ~ pH, small_tree, n_classes = 3, permutations = 0, cpus = 1), 'optima') )

  # Every taxon with the same optimum: a warning, no tests.
  flat <- matrix(1, 6, 6, dimnames = dimnames(small))
  expect_warning(rf <- phylo_signal(flat, site, ~ pH, small_tree, n_classes = 3, permutations = 9, cpus = 1),
                 'same niche difference')
  expect_true(all(is.na(rf$r)))

  # Sparse tables, and an object's metadata and tree (an rbiom object).
  ref9 <- no_mieco(phylo_signal(small, site, ~ pH, small_tree, n_classes = 3, permutations = 9, cpus = 1))
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(small, sparse = TRUE)
    expect_identical(no_mieco(phylo_signal(sp, site, ~ pH, small_tree, n_classes = 3, permutations = 9, cpus = 1)), ref9)
    md <- data.frame(.sample = rownames(site), site, row.names = NULL)
    rb <- structure(list(counts = Matrix::Matrix(t(small), sparse = TRUE), metadata = md, tree = small_tree),
                    class = 'rbiom')
    expect_identical(no_mieco(phylo_signal(rb, formula = ~ pH, n_classes = 3, permutations = 9, cpus = 1)), ref9)
  }
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(
      no_mieco(phylo_signal(slam::as.simple_triplet_matrix(small), site, ~ pH, small_tree, n_classes = 3,
                            permutations = 9, cpus = 1)), ref9)



  # Errors. ====

  expect_error(phylo_signal(small, site, ~ pH, small_tree, taxa_dm = pd), 'either `tree` or `taxa_dm`')
  expect_error(phylo_signal(small, site, ~ pH), '`tree` or `taxa_dm` is required')
  expect_error(phylo_signal(small, NULL, ~ pH, small_tree), '`data` is required')
  expect_error(phylo_signal(small, list(1), ~ pH, small_tree), '`data` must be a data frame')
  expect_error(phylo_signal(small, data.frame(k = letters[1:6]), tree = small_tree), 'no numeric column')
  expect_error(phylo_signal(small, site2, ~ kind, small_tree), "Not numeric: 'kind'.*Niche optima")
  expect_error(phylo_signal(small, site, ~ pH, small_tree, scale = NA), '`scale` must be TRUE or FALSE')
  expect_error(phylo_signal(small, site, ~ pH, small_tree, progressive = 1), '`progressive` must be TRUE or FALSE')
  expect_error(phylo_signal(small, site, ~ pH, small_tree, breaks = 1:3, n_classes = 2), 'not both')
  expect_error(phylo_signal(small, site, ~ pH, small_tree, method = 'x'), 'should be one of')
  expect_error(phylo_signal(small, site, ~ pH, small_tree, p_adjust = 'x'), '`p_adjust` must be one of')
  expect_error(phylo_signal(small, site, ~ pH, small_tree, n_classes = 0), '`n_classes` must be')
  expect_error(phylo_signal(small, site, ~ pH, small_tree, permutations = matrix(1:5, 1)), '6 columns \\(one per taxon\\)')
  expect_error(phylo_signal(-small, site, ~ pH, small_tree), 'negative')
  expect_error(phylo_signal(unname(small), site, ~ pH, small_tree), 'taxa names')
  dup <- small
  colnames(dup)[[2]] <- 'A'
  expect_error(phylo_signal(dup, site, ~ pH, taxa_dm = pd), 'duplicated taxa names: "A"')
  expect_error(suppressMessages(phylo_signal(cbind(small[, 1:2], C = 0), site, ~ pH, small_tree)), 'at least 3 taxa present in some sample; it has 2')
  expect_error(phylo_signal(small, site, ~ pH, read_tree('(A:1,B:1,C:1);')), '3 features of `counts` are not in `tree`')
  expect_error(phylo_signal(small, site, ~ pH, structure(list(), class = 'phylo')), 'not a valid phylo')
  nb <- small_tree
  nb$edge.length <- NULL
  expect_error(phylo_signal(small, site, ~ pH, nb), 'branch lengths')
  nb <- small_tree
  nb$edge.length[[1]] <- -1
  expect_error(phylo_signal(small, site, ~ pH, nb), 'negative branch lengths')
  expect_error(phylo_signal(small, site, ~ pH, taxa_dm = as.dist(1 - diag(6))),
               'Every pair of taxa is at the same phylogenetic distance')
  expect_error(phylo_signal(small, site, ~ pH, taxa_dm = dist(1:5)), 'one row per taxon')

  # A variable that isn't numeric is an error about `formula`, naming the
  # column, as bioenv()'s.
  e <- tryCatch(phylo_signal(small, site2, c('pH', 'kind'), small_tree), mieco_input_error = function (e) e)
  expect_identical(e$arg, 'formula')
  expect_identical(e$columns, 'kind')
  e <- tryCatch(phylo_signal(small, site2, ~ pH + log(t) + nope, small_tree), mieco_input_error = function (e) e)
  expect_identical(e$arg, 'formula')
  expect_true(grepl("Not found in `data`: 'nope'", conditionMessage(e)))
  e <- tryCatch(phylo_signal(small, cbind(site, k = 1), ~ pH + k, small_tree), mieco_input_error = function (e) e)
  expect_identical(c(e$arg, e$columns), c('formula', 'k'))
  e <- tryCatch(phylo_signal(small, cbind(site, k = c(1:5, Inf)), ~ pH + k, small_tree), mieco_input_error = function (e) e)
  expect_identical(c(e$arg, e$columns), c('data', 'k'))



  # The schema: column names for `formula`, as phylo_signal() takes them;
  # a tree needed, as for mpd_ses(). ====

  r <- mieco_resolve('phylo_signal', list(formula = c('pH', 't')), site)
  expect_identical(r$problems, list())
  expect_identical(r$args$formula, '~pH + t')
  expect_identical(mieco_resolve('phylo_signal', list(formula = list('pH', 't')), site)$args$formula, '~pH + t')
  expect_identical(mieco_check('phylo_signal', list(formula = c('pH', 't')), site)$formula, '~pH + t')
  r <- mieco_resolve('phylo_signal', list(formula = c('pH', 'nope')), site)
  expect_identical(r$problems[[1]]$arg, 'formula')
  expect_true(grepl("doesn't have: nope", r$problems[[1]]$message))
  expect_true(grepl('column names', mieco_resolve('phylo_signal', list(formula = c('pH', '~ t')), site)$problems[[1]]$message))
  expect_error(mieco_check('permanova', list(formula = c('pH', 't')), site), 'must be a formula, or its parts')
  expect_true(isTRUE(mieco_schema('phylo_signal')$needs$tree))



  # The plot's title: the result's own, not mantel_correlogram()'s. ====

  titles <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot_correlogram(x, ...)
    txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- unlist(op[[2]], recursive = TRUE)
      a[vapply(a, is.character, logical(1))]
    }))
    unique(unlist(txt))
  }
  expect_true('Phylogenetic Signal in Niche Preferences' %in% titles(res))
  expect_false('Mantel correlogram' %in% titles(res))
  expect_true('Mine' %in% titles(res, main = 'Mine'))
  expect_true('Mine' %in% titles(set_mieco(res, title = 'Mine')))



  # cpus. ====

  r1 <- suppressMessages(phylo_signal(cm, meta, ~ pH, tr, permutations = 99, cpus = 1))
  r2 <- suppressMessages(phylo_signal(cm, meta, ~ pH, tr, permutations = 99, cpus = 2))
  expect_identical(r1, r2)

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
