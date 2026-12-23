# (Validation tier. The build tier's tests/full/build/test-indicator_species.r has the rest.)

#test_that("indicator_species", {

  # indicator_species() against indicspecies::multipatt() and strassoc(),
  # and labdsv::indval() (outputs only: they are GPL). Fixture:
  # data-raw/expected/indicator_species.r. The permutations there are
  # mieco's own (seed `ref$seed`), so p-values must be identical, with
  # random and with supplied permutations.

  max_cpus <- 4L

  ref  <- readRDS(file.path('..', 'expected', 'indicator_species.rds'))
  x    <- ref$x
  grp  <- ref$grp
  perm_mat <- function (n, strata = NULL)
    t(.Call(C_perm_indices, n, ref$n_perm, strata, ref$seed))

  # NA where either is NA; the largest absolute difference elsewhere.
  same_na  <- function (a, b) identical(is.na(a), is.na(b))
  max_diff <- function (a, b) { ok <- !is.na(a) & !is.na(b); max(abs(a[ok] - b[ok]), 0) }

  # The texts a plot draws with graphics::text(): its subtitle and caption
  # among them.
  plot_texts <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    unlist(lapply(grDevices::recordPlot()[[1]], function (cl)
      if (identical(cl[[2]][[1]]$name, 'C_text')) cl[[2]][[3]] ))
  }


  # Every multipatt() case. ====

  case_args <- function (nm) {
    f    <- strsplit(nm, '/', fixed = TRUE)[[1]]
    args <- list(counts = x, groups = grp, index = f[[1]])
    switch(
      f[[2]],
      pa          = { args$counts <- ref$xpa },
      rel         = { args$counts <- ref$xrel },
      duleg       = { args$max_order <- 1L },
      strata      = { args$strata <- ref$strata },
      negative    = { args$counts <- ref$x_vary;   args$negative <- TRUE },
      negative_pa = { args$counts <- ref$xpa_vary; args$negative <- TRUE },
      max2        = { args$max_order <- 2L },
      restcomb    = { args$combinations <- c(1, 3, 5, 6) },
      restcomb_all  = { args$combinations <- c('forest', 'marsh', 'forest+marsh+meadow') },
      restcomb_max2 = { args$combinations <- c(1, 2, 4, 7); args$max_order <- 2L },
      four        = { args$counts <- ref$x4; args$groups <- ref$grp4 },
      four_min2   = { args$counts <- ref$x4; args$groups <- ref$grp4
                      args$min_order <- 2L; args$max_order <- 3L },
      four_restcomb = { args$counts <- ref$x4; args$groups <- ref$grp4
                        args$combinations <- c(2, 5, 7, 11, 14) } )
    args
  }

  for (nm in names(ref$cases)) {

    cs   <- ref$cases[[nm]]
    args <- c(case_args(nm), list(p_adjust = 'none', seed = ref$seed, permutations = ref$n_perm, cpus = 1L))
    d    <- do.call(indicator_species_details, args)
    r    <- d$result
    ok   <- !cs$near_tie

    # Every combination's value.
    expect_identical(colnames(d$strength), cs$comb, info = nm)
    expect_true(same_na(d$strength, cs$str), info = nm)
    expect_true(max_diff(d$strength, cs$str) < 1e-12, info = nm)

    # The best combination, its value, A and B, and the p-value.
    expect_true(same_na(r$stat, cs$stat), info = nm)
    expect_true(max_diff(r$stat, cs$stat) < 1e-12, info = nm)
    expect_identical(r$combination[ok], cs$best[ok], info = nm)
    # With restcomb, multipatt() tests a best combination of all the groups
    # (and gives 1); mieco never does (NA), as multipatt() without it.
    all_k <- r$n_groups %in% length(unique(args$groups))
    expect_true(all(is.na(r$p_value[all_k])), info = nm)
    if (grepl('restcomb', nm)) cs$p_value[all_k & cs$p_value %in% 1] <- NA
    expect_identical(r$p_value[ok], cs$p_value[ok], info = nm)
    if (!is.null(cs$a)) {
      expect_true(max_diff(r$a[ok], cs$a[ok]) < 1e-12 && same_na(r$a[ok], cs$a[ok]), info = nm)
      expect_true(max_diff(r$b[ok], cs$b[ok]) < 1e-12 && same_na(r$b[ok], cs$b[ok]), info = nm)
    }
    else {
      expect_true(all(is.na(r$a)) && all(is.na(r$b)), info = nm)
    }

    # The same permutations, supplied as a matrix.
    args$permutations <- perm_mat(nrow(args$counts), if (!is.null(args$strata)) ref$strata - 1L)
    args$strata <- NULL
    r2 <- do.call(indicator_species, args)
    expect_identical(r2$p_value, r$p_value, info = nm)
    expect_identical(attr(r2, 'permutation'), 'supplied matrix', info = nm)
  }


  # strassoc(): single groups, every index, and A and B. ====

  ix <- c(IndVal = 'indval', IndVal.g = 'indval_g', r = 'r', r.g = 'r_g')


  # Determinism: any cpus, the same seed, dense = sparse, margin. ====

  set.seed(11)
  y  <- matrix(rpois(60 * 80, 1) * rbinom(60 * 80, 1, 0.3), 60, 80,
               dimnames = list(paste0('S', 1:60), paste0('T', 1:80)))
  yg <- sample(rep(c('p', 'q', 'r', 's'), c(10, 15, 15, 20)))
  y[yg == 'p', 1:5] <- y[yg == 'p', 1:5] + 2

  for (index in ix) {
    r1 <- indicator_species(y, yg, index = index, permutations = 299, seed = 3, cpus = 1L)
    for (cpus in 2:max_cpus)
      expect_identical(indicator_species(y, yg, index = index, permutations = 299, seed = 3, cpus = cpus), r1, info = index)
    expect_identical(indicator_species(y, yg, index = index, permutations = 299, seed = 3, cpus = 1L), r1)
    expect_identical(no_mieco(indicator_species(t(y), yg, margin = 2L, index = index, permutations = 299, seed = 3, cpus = 1L)), no_mieco(r1))
    expect_identical(indicator_species(Matrix::Matrix(y, sparse = TRUE), yg, index = index, permutations = 299, seed = 3, cpus = 1L), r1)
    expect_identical(indicator_species(slam::as.simple_triplet_matrix(y), yg, index = index, permutations = 299, seed = 3, cpus = 1L), r1)
  }


  # da_test(): the registry and its aliases. ====

  expect_error(mieco_check('da_sensitivity', list(test = 'indicator_species')), '`test` must be one of')


  # Attributes, printing, the plot. ====

  expect_true(is_mieco(r1, 'indicator_species') && is.data.frame(r1))
  expect_identical(get_mieco(r1, 'kind'), c('indicator_species', 'da', 'features'))
  expect_identical(names(r1), c('feature', 'combination', 'combination_id', 'n_groups', 'stat',
                                'a', 'b', 'p_value', 'p_adjusted', 'reject'))
  expect_identical(
    names(attributes(r1)),
    c('names', 'row.names', 'class', 'method', 'index', 'groups', 'combinations',
      'alpha', 'p_adjust', 'n_perm', 'permutation', 'means', 'n_samples', '.mieco') )
  expect_identical(attr(r1, 'method'), 'indicator_species')
  expect_identical(attr(r1, 'p_adjust'), 'BH')
  expect_identical(attr(r1, 'permutation'), 'free')
  expect_identical(dim(attr(r1, 'means')), c(4L, 80L))
  expect_equal(attr(r1, 'means')['p', ], colMeans(y[yg == 'p', ]))
  expect_true(is.integer(r1$combination_id) && is.integer(r1$n_groups))

  out <- utils::capture.output(print(r1))
  expect_true(any(grepl('Indicator species (r.g)', out, fixed = TRUE)))

#})
